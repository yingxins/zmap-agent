"""Settings for the ZMAP agent. Defaults live here; config.json next to this file overrides them,
and environment variables named ZMAP_<KEY> (e.g. ZMAP_QUERY_ENGINE=first) override both."""

import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DEFAULTS = {
    "port": 51601,
    "registry_dir": "registry",                       # holds derived/genes.GRCz11.Ensembl99.tsv.gz and groups.tsv
    "c4_host": "c4",                                  # the Host alias from ~/.ssh/config
    # Paths on the cluster: set them in config.json (see config.example.json).
    "c4_dir": "/path/on/cluster/ZMAP/agent/multiomics_registry",   # the ZMAP registry and job folder
    "remote_python": "/path/on/cluster/anaconda3/bin/python",
    "zmap_tools_python": "/path/on/cluster/anaconda3/envs/ZMAP-cpu/bin/python",   # where zmap-tools imports
    "doublet_rscript": "/path/on/cluster/anaconda3/envs/doublets/bin/Rscript",   # R with scDblFinder
    "scib_python": "/path/on/cluster/anaconda3/envs/scib/bin/python",   # Python with scib-metrics (batch effects)
    "integrate_python": "/path/on/cluster/anaconda3/envs/integrate/bin/python",   # Scanorama and scVI
    "diff_python": "",                                # PyDESeq2 / pertpy ("" = integrate_python)
    "edger_rscript": "",                              # R with edgeR ("" = doublet_rscript)
    "annotate_partition": "",                         # SLURM partition for ZMAP annotation ("" = default)
    "query_engine": "first",                          # off | first (the structured query layer answers file questions)
    "agent_engine": "first",                          # off | first: the local model dispatches questions, answers freely
    "router_engine": "first",                         # off | first (ask whether a question means the upload or ZMAP)
    "intent_engine": "first",                         # off | first: vector matching over the tool cards where rules give up
    "literature": "on",                               # on | off: search Europe PMC / PubMed (free, no key) for papers
    "log": True,                                      # write logs/dialog_log.jsonl
    "model_idle_seconds": 600,
}
CHOICES = {"query_engine": ("off", "first"), "router_engine": ("off", "first"),
           "intent_engine": ("off", "first"), "agent_engine": ("off", "first"), "literature": ("on", "off")}


def load():
    config = dict(DEFAULTS)
    path = ROOT / "config.json"
    if path.is_file():
        config.update(json.loads(path.read_text(encoding="utf-8")))
    for key, default in DEFAULTS.items():
        value = os.environ.get(f"ZMAP_{key.upper()}")
        if value is None:
            continue
        if isinstance(default, bool):
            config[key] = value.lower() not in ("0", "false", "no", "off", "")
        elif isinstance(default, int):
            config[key] = int(value)
        else:
            config[key] = value
    for key, allowed in CHOICES.items():
        if config[key] == "shadow":   # the comparison mode was retired once the new paths answered everything
            config[key] = "first"
        if config[key] not in allowed:
            raise SystemExit(f"config: {key} must be one of {', '.join(allowed)} (got {config[key]!r})")
    config["registry_dir"] = str((ROOT / config["registry_dir"]).resolve())
    return config


CONFIG = load()
