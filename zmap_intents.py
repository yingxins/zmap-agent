"""Vector intent matching over the tool cards (zmap_cards), for questions the rules are unsure about.

Rules keep priority. This runs only where a rule would otherwise give up: the reference router about to ask
"which gene?", a question no workflow matched, or a question about to go to the 4B model. The question is embedded
with the local Qwen3-Embedding model and compared with every card's examples:

  · score ≥ HIGH and clearly ahead of the next card → carry out that card's action (a C4 action still only
    shows a plan; nothing is sent before the user confirms it)
  · score ≥ LOW → ask "你是想……吗？" and act on a yes
  · otherwise, or when the best card is a decoy → nothing; the usual fallback continues

Thresholds were tuned on eval/intents.jsonl, phrasings that are not among the cards' examples.
"""

import hashlib
import json
import os
import sys
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from tempfile import NamedTemporaryFile
from threading import Lock
from zipfile import BadZipFile

import numpy as np

from zmap_cards import CARDS, BY_KEY

INSTRUCTION = "Identify which single-cell analysis action the user asks the assistant to perform."
HIGH = 0.80
LOW = 0.70
MARGIN = 0.04
SAFE_MARGIN = 0.02
CONVERSATIONAL = ("help", "chitchat")   # replies that only talk: never ask "which one" between them
CLOSE = 0.02       # another action this close to the best: offer both
INDEX_PATH = Path(__file__).resolve().parent / "cache" / "card_vectors.npz"
EXAMPLES = tuple((card.key, text) for card in CARDS for text in card.examples)
INDEX_KEY = hashlib.sha256(json.dumps((INSTRUCTION, EXAMPLES), ensure_ascii=False).encode()).hexdigest()
LOCK = Lock()


@dataclass
class Intent:
    card: object
    score: float
    margin: float
    ranking: list        # [(key, score)], best first

    @property
    def alternatives(self):
        """Actions scored almost as high as the best one (within CLOSE): ask which, rather than guess."""
        conversational = self.card.action in CONVERSATIONAL
        return [BY_KEY[key] for key, score in self.ranking
                if BY_KEY[key].action and self.score - score <= CLOSE
                and not (conversational and BY_KEY[key].action in CONVERSATIONAL and key != self.card.key)]

    def _lead_over_actions(self):
        """How far ahead of the next analysis action (decoys and small talk do not count): for help or thanks."""
        if self.card.action not in CONVERSATIONAL:
            return 0.0
        others = [score for key, score in self.ranking[1:] if BY_KEY[key].action and BY_KEY[key].action not in CONVERSATIONAL]
        return self.score - (others[0] if others else 0.0)

    @property
    def decision(self):
        if self.card.action is None:
            return "none"
        # A C4 action only shows a plan (the user still confirms it), and help only explains: a smaller lead will do.
        needed = SAFE_MARGIN if (self.card.c4 or self.card.action in CONVERSATIONAL) else MARGIN
        alone = len(self.alternatives) <= 1
        if self.score >= HIGH and alone and (self.margin >= needed or self._lead_over_actions() >= MARGIN):
            return "act"
        if self.score >= LOW:
            return "confirm"
        return "none"


def _normalise(vectors):
    vectors = np.asarray(vectors, dtype=np.float32)
    lengths = np.linalg.norm(vectors, axis=1, keepdims=True)
    if not np.isfinite(vectors).all() or (lengths <= 0).any():
        raise ValueError("unusable embedding")
    return vectors / lengths


@contextmanager
def encoder():
    """encode(texts) → unit vectors. ZMAP_EMBED_GGUF=<path> uses llama-cpp-python in process (tests, tuning);
    otherwise the app's shared llama-server (zmap_vector.embedding_model)."""
    gguf = os.environ.get("ZMAP_EMBED_GGUF")
    if gguf:
        model = _in_process(gguf)
        yield lambda texts: _normalise([model.embed(_prompt(t)) for t in texts])
        return
    from zmap_vector import MODEL_LOCK, embedding_model

    if not MODEL_LOCK.acquire(timeout=3):        # the same server as zmap_vector's intents
        raise TimeoutError("embedding model busy")
    try:
        with embedding_model(instruction=None) as encode_raw:
            yield lambda texts: encode_raw([_prompt(t) for t in texts])
    finally:
        MODEL_LOCK.release()


_MODELS = {}


def _in_process(path):
    if path not in _MODELS:
        import llama_cpp

        _MODELS[path] = llama_cpp.Llama(model_path=path, embedding=True, n_ctx=2048, verbose=False,
                                        pooling_type=llama_cpp.LLAMA_POOLING_TYPE_LAST)
    return _MODELS[path]


def _prompt(text):
    return f"Instruct: {INSTRUCTION}\nQuery: {text}"


def index(encode):
    try:
        with np.load(INDEX_PATH, allow_pickle=False) as cached:
            if cached["key"].item() == INDEX_KEY and cached["vectors"].shape[0] == len(EXAMPLES):
                return cached["vectors"]
    except (OSError, KeyError, ValueError, TypeError, BadZipFile, EOFError):
        pass
    texts = [text for _, text in EXAMPLES]
    vectors = np.concatenate([encode(texts[i:i + 8]) for i in range(0, len(texts), 8)])
    INDEX_PATH.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=INDEX_PATH.parent, delete=False, suffix=".npz") as stream:
        staged = Path(stream.name)
    try:
        np.savez_compressed(staged, key=INDEX_KEY, vectors=vectors)
        staged.replace(INDEX_PATH)
    finally:
        staged.unlink(missing_ok=True)
    return vectors


def rank(vectors, query):
    """Per card: the best similarity over its examples."""
    best = {}
    for (key, _), score in zip(EXAMPLES, vectors @ query):
        best[key] = max(best.get(key, -1.0), float(score))
    return sorted(best.items(), key=lambda item: item[1], reverse=True)


_ERRORS = []


def last_error():
    """Why the last classify() could not use the model, or None."""
    return _ERRORS[0] if _ERRORS else None


def classify(text, encode=None):
    """Intent for one question, or None when the model cannot be used."""
    text = (text or "").strip()
    if not text or len(text) > 400:
        return None
    if not LOCK.acquire(timeout=3):
        _ERRORS[:] = ["busy: the card vectors are still being built"]
        return None
    try:
        if encode is not None:
            ranking = rank(index(encode), encode([text])[0])
        else:
            with encoder() as encode_now:
                ranking = rank(index(encode_now), encode_now([text])[0])
    except Exception as exc:  # noqa: BLE001 — the matcher is optional; the reason goes to the usage log
        _ERRORS[:] = [f"{type(exc).__name__}: {exc}"[:300]]
        print(f"[zmap intents] vector matching unavailable: {_ERRORS[0]}", file=sys.stderr, flush=True)
        return None
    finally:
        LOCK.release()
    _ERRORS.clear()
    (key, score), second = ranking[0], ranking[1][1]
    return Intent(BY_KEY[key], score, score - second, ranking[:4])


def warm():
    """Build (or load) the card example vectors so the first unsure question does not wait for them."""
    with LOCK, encoder() as encode:
        index(encode)
