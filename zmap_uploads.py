"""Stream selected data files into the local ZMAP workspace."""

from pathlib import Path
import re
import secrets
import shutil
from tempfile import TemporaryDirectory
from zmap_i18n import T


class UploadError(Exception):
    pass


DATASET_SUFFIXES = (".h5ad", ".rds", ".rds.gz")
UPLOAD_ID = re.compile(r"[0-9a-f]{32}")


def receive_dataset(root, name, size, source):
    if not name or name in {".", ".."} or any(char in "/\\" or ord(char) < 32 for char in name):
        raise UploadError(T("文件名无效。"))
    if not name.casefold().endswith(DATASET_SUFFIXES):
        raise UploadError(T("请选择 .h5ad、.rds 或 .rds.gz 文件。"))
    if size <= 0:
        raise UploadError(T("请选择非空文件。"))

    root.mkdir(parents=True, exist_ok=True, mode=0o700)
    if size > shutil.disk_usage(root).free:
        raise UploadError(T("本机剩余空间不足，无法保存这个文件。"))

    with TemporaryDirectory(prefix=".upload-", dir=root) as temporary:
        directory = Path(temporary)
        path = directory / name
        with path.open("xb") as target:
            remaining = size
            while remaining:
                chunk = source.read(min(remaining, 1024 * 1024))
                if not chunk:
                    raise UploadError(T("文件没有传完，请重新上传。"))
                target.write(chunk)
                remaining -= len(chunk)
        saved = root / secrets.token_hex(16)
        directory.rename(saved)
    return saved / name


PENDING = ".unsaved"          # results not saved yet: usable in the conversation, not listed, removed when declined


def saved_dataset(root, upload_id):
    if not isinstance(upload_id, str) or not UPLOAD_ID.fullmatch(upload_id):
        raise UploadError(T("找不到这份已上传的数据。"))
    directory = root / upload_id
    if not directory.is_dir():
        directory = root / PENDING / upload_id
    if not directory.is_symlink() and directory.is_dir():
        files = [path for path in directory.iterdir()
                 if path.name.casefold().endswith(DATASET_SUFFIXES) and not path.is_symlink() and path.is_file()]
        if len(files) == 1:
            return files[0]
    raise UploadError(T("找不到这份已上传的数据。"))


def list_saved_datasets(root):
    if not root.is_dir():
        return []
    files = []
    for directory in root.iterdir():
        if UPLOAD_ID.fullmatch(directory.name):
            try:
                path = saved_dataset(root, directory.name)
                files.append((path.stat().st_mtime_ns, path))
            except (UploadError, OSError):
                continue
    return [{"upload_id": path.parent.name, "name": path.name} for _, path in sorted(files, reverse=True)]


def describe_dataset(path):
    size = path.stat().st_size
    size_text = T("{0:,} 字节", size) if size < 1024 ** 2 else f"{size / 1024 ** 2:,.2f} MiB"
    suffix = ".rds.gz" if path.name.casefold().endswith(".rds.gz") else path.suffix.casefold()
    rows = [[T("文件名"), path.name], [T("格式"), suffix], [T("大小"), size_text]]
    if suffix == ".h5ad":
        try:
            from zmap_h5ad import describe_h5ad

            rows.extend(describe_h5ad(path))
        except (ImportError, OSError, TypeError, ValueError, KeyError, OverflowError, RuntimeError):
            rows.append([T("H5AD 结构"), T("本机暂时无法读取结构。")])
    return {"kind": "dataset_summary", "upload_id": path.parent.name, "name": path.name,
            "headings": [T("项目"), T("摘要")], "rows": rows}


def is_pending(root, upload_id):
    return isinstance(upload_id, str) and bool(UPLOAD_ID.fullmatch(upload_id)) and (root / PENDING / upload_id).is_dir()


def keep_pending(root, upload_id):
    """「保存」: the unsaved result becomes an ordinary upload (same id, so the conversation keeps pointing at it)."""
    if not is_pending(root, upload_id):
        raise UploadError(T("这个结果已经不在了（可能已保存或已丢弃）。"))
    (root / PENDING / upload_id).rename(root / upload_id)
    return saved_dataset(root, upload_id)


def drop_pending(root, upload_id):
    if is_pending(root, upload_id):
        shutil.rmtree(root / PENDING / upload_id)


REPLACED = ".replaced"        # the previous version of a file a result was written into (kept for a week)


def replace_original(root, result_id, original_id):
    """「保存到原文件」: the result (it already holds everything the original had) takes the original's place,
    under the original's name and id; the previous version is kept in uploads/.replaced/<id>/ for a week."""
    import time

    original = saved_dataset(root, original_id)
    if is_pending(root, result_id):
        result = next(p for p in (root / PENDING / result_id).iterdir() if p.is_file())
    else:
        result = saved_dataset(root, result_id)
    backup = root / REPLACED / original_id
    backup.mkdir(parents=True, exist_ok=True)
    kept = backup / f"{time.strftime('%Y%m%d-%H%M%S')}__{original.name}"
    original.rename(kept)
    result.rename(original)
    shutil.rmtree(result.parent, ignore_errors=True)
    return original, kept


def clean_pending(root, max_age=24 * 3600):
    """Unsaved results nobody answered for a day are removed (at start-up), and replaced versions after a week."""
    import time

    replaced = root / REPLACED
    if replaced.is_dir():
        for directory in replaced.iterdir():
            try:
                for item in directory.iterdir():
                    if time.time() - item.stat().st_mtime > 7 * 24 * 3600:
                        item.unlink()
                if not any(directory.iterdir()):
                    directory.rmdir()
            except OSError:
                continue
    folder = root / PENDING
    if not folder.is_dir():
        return
    for directory in folder.iterdir():
        try:
            if UPLOAD_ID.fullmatch(directory.name) and time.time() - directory.stat().st_mtime > max_age:
                shutil.rmtree(directory)
        except OSError:
            continue


def delete_dataset(root, upload_id):
    """The 「×」 in the list of uploaded data: removes that upload (its folder under uploads/) for good."""
    path = saved_dataset(root, upload_id)
    directory = path.parent
    if directory.parent.resolve() not in (root.resolve(), (root / PENDING).resolve()):
        raise UploadError(T("找不到这份已上传的数据。"))
    shutil.rmtree(directory)
    return path.name
