"""Build the downloadable project, single-file viewer, and static website."""
import argparse
import base64
import json
import shutil
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def encoded_file(path, mime):
    encoded = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"data:{mime};base64,{encoded}"


def build(out, site=None):
    web = ROOT / "web"
    out.mkdir(parents=True, exist_ok=True)
    results = ROOT / "results"
    for name in ("evaluation.json", "forces.json", "timing.json"):
        source = ROOT / "work" / name
        if source.exists():
            report = json.loads(source.read_text(encoding="utf-8"))
            if name == "forces.json" and "checkpoint_path" in report:
                report["checkpoint_path"] = Path(report["checkpoint_path"]).name
            (results / name).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    source = (web / "data.js").read_text(encoding="utf-8").strip()
    prefix = "window.CRYSTAL_AUDIT = "
    if not source.startswith(prefix) or not source.endswith(";"):
        raise ValueError("Unexpected viewer data format")
    payload = json.loads(source[len(prefix):-1])
    payload["meta"]["queueUrl"] = encoded_file(web / "queue.csv", "text/csv")
    payload["meta"]["dossier"] = encoded_file(ROOT / "REVIEW.md", "text/markdown")
    script = prefix + json.dumps(payload, separators=(",", ":")).replace("<", r"\u003c") + ";"
    template = (web / "index.html").read_text(encoding="utf-8")
    marker = '<script src="data.js"></script>'
    if template.count(marker) != 1:
        raise ValueError("Missing viewer script marker")
    (out / "CrystalAudit.html").write_text(
        template.replace(marker, "<script>" + script + "</script>"), encoding="utf-8")
    shutil.copyfile(ROOT / "REVIEW.md", web / "REVIEW.md")
    if site:
        shutil.copytree(web, site, dirs_exist_ok=True)
    archive = out / "CrystalAudit-source.zip"
    with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as bundle:
        files = [*ROOT.glob("*.py"), *ROOT.glob("*.md"), ROOT / ".gitignore", ROOT / "LICENSE"]
        for directory in ("web", "data", "results"):
            files.extend(p for p in (ROOT / directory).rglob("*")
                         if p.is_file() and "__pycache__" not in p.parts)
        for path in sorted(files):
            bundle.write(path, "crystalaudit/" + path.relative_to(ROOT).as_posix())
    with zipfile.ZipFile(archive) as bundle:
        if bundle.testzip() is not None:
            raise ValueError("Archive failed CRC check")
    if site:
        shutil.copyfile(archive, site / archive.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "work" / "release")
    parser.add_argument("--site", type=Path)
    args = parser.parse_args()
    build(args.out, args.site)
