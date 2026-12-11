"""Restore missing generated files from the published CrystalAudit release."""
import hashlib
import io
from pathlib import Path
import tempfile
import urllib.request
import zipfile

ROOT = Path(__file__).resolve().parents[1]
URL = "https://crystalaudit.nurarara.chatgpt.site/CrystalAudit-source.zip"
RELEASE_SHA256 = "5673717255af3a7874b7104a46eec03336f7b17516bdc41eac911587f0a9873d"
ASSETS = ("web/data.js", "web/queue.csv", "results/forces.json")


def restore():
    missing = [name for name in ASSETS if not (ROOT / name).exists()]
    if not missing:
        print("All release data files are present.")
        return
    with urllib.request.urlopen(URL, timeout=90) as response:
        archive = response.read()
    if hashlib.sha256(archive).hexdigest() != RELEASE_SHA256:
        raise ValueError("Archive differs from the pinned release")
    with zipfile.ZipFile(io.BytesIO(archive)) as bundle:
        for name in missing:
            target = ROOT / name
            target.parent.mkdir(parents=True, exist_ok=True)
            data = bundle.read("crystalaudit/" + name)
            with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as file:
                file.write(data)
                staged = Path(file.name)
            staged.replace(target)
            print("Restored", name)


if __name__ == "__main__":
    restore()
