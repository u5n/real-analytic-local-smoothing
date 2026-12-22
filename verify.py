"""Offline verification of a manuscript distribution. This command only reads files."""
import sys
sys.dont_write_bytecode = True

import argparse
import hashlib
import json
import re
import zipfile
from pathlib import Path

import jsonschema
import pymupdf
import yaml
from scripts.estimates import run

ROOT = Path(__file__).resolve().parent
TITLE = "Local smoothing for the wave equation on real-analytic manifolds and sharp compression in negative curvature"
STEM = "Real-Analytic-Local-Smoothing-1.0.0"
EXPECTED_COUNTS = [43, 73, 61, 51, 74, 7, 17, 40, 15, 20, 7]
PAGES = (34, 38)
PAPER = "paper_11a"
VERSION = "1.0.0"
BASELINE = "636ceacaedc04011e6bcd9316c6c7c670aac00e5aee5efd783a692fc6afb7d60"
SCHEMA_HASH = "0b8d22140da702d766df318dcff3a91af2f39521298dcf36d76315fd99cc169b"
ORCID = "https://orcid.org/0009-0001-3656-0400"
PDF = STEM + ".pdf"
ARCHIVE = STEM + "-source.zip"
FILES = [PDF, "main.tex", "README.md", "CITATION.cff", "LICENSE",
         "LICENSE-paper.txt", "SUBMISSION_PACK.md", "verify.py",
         "requirements.txt", "frozen_sha256.json", "scripts/__init__.py",
         "scripts/estimates.py", "scripts/compile.log", "scripts/package.py",
         "scripts/cff-1.2.0/schema.json", "scripts/cff-1.2.0/LICENSE",
         ".gitattributes", ".gitignore"]


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def inspect_baseline(folder, required):
    manifest = ROOT / "frozen_sha256.json"
    require(sha(manifest) == BASELINE, "The inventory has changed")
    old = json.loads(manifest.read_text("utf8"))
    require(len(old) == 263 and all(re.fullmatch(r"[a-f0-9]{64}", x)
            for x in list(old) + list(old.values())), "Bad inventory")
    if folder is None:
        folder = ROOT.parent / "13.fluid_pde_harmonic"
    else:
        required = True
    if not folder.is_dir():
        require(not required, "The requested external archive is missing")
        return "SKIP (external archive absent, inventory digest checked)"
    seen = set()
    for path in folder.rglob("*"):
        if not path.is_file():
            continue
        name = path.relative_to(folder).as_posix()
        key = hashlib.sha256(name.encode("utf8")).hexdigest()
        require(key in old, "Additional file in archive: " + name)
        require(sha(path) == old[key], "Changed archive file: " + name)
        seen.add(key)
    require(seen == set(old), "Missing files in external archive")
    return len(seen)


def inspect_citation():
    schema_path = ROOT / "scripts/cff-1.2.0/schema.json"
    require(sha(schema_path) == SCHEMA_HASH, "CFF schema digest")
    schema = json.loads(schema_path.read_text("utf8"))
    # Only local references are needed for the bundled schema.
    require(all(ref.startswith("#/") for ref in re.findall(
        r'"\$ref"\s*:\s*"([^"]+)"', json.dumps(schema))), "External schema reference")
    cff = yaml.safe_load((ROOT / "CITATION.cff").read_text("utf8"))
    jsonschema.Draft7Validator.check_schema(schema)
    jsonschema.Draft7Validator(schema, format_checker=jsonschema.FormatChecker()).validate(cff)
    author = [{"family-names": "Huang", "given-names": "Haozun", "orcid": ORCID}]
    require(cff["cff-version"] == "1.2.0" and cff["license"] == "MIT", "CFF metadata")
    pref = cff["preferred-citation"]
    require(pref["title"] == TITLE and pref["license"] == "CC-BY-4.0"
            and pref["type"] == "unpublished", "Manuscript citation")
    for entry in (cff, pref):
        require(entry["authors"] == author and str(entry["version"]) == VERSION,
                "Author or version mismatch")
    total = 0
    digits = ORCID.rsplit("/", 1)[1].replace("-", "")
    for digit in digits[:-1]:
        total = (total + int(digit)) * 2
    require(str((12-total % 11) % 11) == digits[-1], "ORCID checksum")
    policy = (ROOT / "LICENSE").read_text("utf8")
    require(all(key in policy for key in ["MIT License", "CC BY 4.0",
            "Permission is hereby granted", "THE SOFTWARE IS PROVIDED"]), "License scope")
    require((ROOT / "LICENSE-paper.txt").read_bytes() ==
            (ROOT / "scripts/cff-1.2.0/LICENSE").read_bytes(), "CC BY legal text")
    return "1.2.0"


def inspect_paper():
    src = (ROOT / "main.tex").read_text("ascii")
    log = (ROOT / "scripts/compile.log").read_text("utf8")
    abstract = re.search(r"\\begin\{abstract\}(.+?)\\end\{abstract\}", src, re.S)
    public = (ROOT/"SUBMISSION_PACK.md").read_text("utf8")
    guide = (ROOT/"README.md").read_text("utf8")
    require(abstract and " ".join(abstract[1].split()).replace("--", "–") in public, "Public abstract differs")
    require(f"Version {VERSION}" in src and f"Version {VERSION}" in guide
            and f"v{VERSION}" in public and PDF in public and ARCHIVE in public,
            "Inconsistent version or download names")
    require(f"runs {sum(EXPECTED_COUNTS)} checks" in guide, "Arithmetic inventory in README")
    errors = re.findall(r"(?im)^(?:!|.*\bwarning\s*:|.*\berror\s*:|"
                        r"(?:Over|Under)full |Missing character:|"
                        r".*undefined (?:references|citations)|.*multiply defined).*", log)
    require(not errors, "TeX diagnostics: " + str(errors[:4]))
    require("Output written on main.pdf" in log and "main.aux" in log and
            "This is pdfTeX" in log, "Missing final pdfLaTeX run")
    require(r"\usepackage[T1]{fontenc}" in src and "pdfkeywords=" in src, "Encoding or keywords")
    require(all(("Theorem " + k) in guide for k in "ABCDE") and TITLE in guide and
            "@unpublished{" in guide and "Huang, Haozun" in guide, "Citation and theorem table")
    require(src.count(r"\begin{main}") == src.count(r"\end{main}") == 5,
            "Main theorem sequence")
    by_kind = {}
    for kind, label in re.findall(r"\\begin\{(main|thm|cor|prop)\}(?:\[[^]]*\])?\s*\\label\{([^}]+)\}", src):
        by_kind.setdefault(kind, []).append(label)
    require(by_kind["main"] == ['anal', 'counter', 'anti', 'nlw', 'even'], "Order of principal statements")
    require("1.1.0" not in guide and "1.1.0" not in public, "Inconsistent release metadata")
    labels = re.findall(r"\\label\{([^}]+)\}", src)
    require(len(labels) == len(set(labels)), "Duplicate label")
    references = set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", src))
    require(references <= set(labels), "Missing labels")
    citations = {k.strip() for many in re.findall(
        r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", src) for k in many.split(",")}
    items = re.findall(r"\\bibitem\{([^}]+)\}", src)
    require(citations == set(items) and len(items) == len(citations), "Citation coverage")
    require(ORCID in src and r"\author{Haozun Huang}" in src, "Byline")
    require(r"\end{document}" in src and not re.search(
        r"\\(?:input|include|includegraphics|bibliography)\s*\{", src), "Source dependency")
    with pymupdf.open(ROOT / PDF) as doc:
        require(PAGES[0] <= len(doc) <= PAGES[1] and
                re.search(r"main\.pdf \(" + str(len(doc)) + r" pages", log),
                "Page count or log inconsistency")
        require(doc.metadata["title"] == TITLE and doc.metadata["author"] == "Haozun Huang",
                "PDF metadata")
        destinations = doc.resolve_names()
        fonts = {}
        links = 0
        for index,page in enumerate(doc):
            body = page.get_text()
            require(len(body.strip()) > 120 and "??" not in body and "\ufffd" not in body,
                    f"Empty page, unresolved reference or missing glyph on {index+1}")
            require(all(0 <= b[0] < b[2] <= page.rect.width + 0.1 and
                        0 <= b[1] < b[3] <= page.rect.height + 0.1
                        for b in page.get_text("blocks")), f"Media box on {index+1}")
            for link in page.get_links():
                if link["kind"] in (pymupdf.LINK_GOTO, pymupdf.LINK_NAMED):
                    if link["kind"] == pymupdf.LINK_NAMED:
                        require(link.get("nameddest") in destinations, "Missing named destination")
                        require(destinations[link["nameddest"]]["page"] == link["page"], "Wrong destination page")
                    require(0 <= link["page"] < len(doc), "Broken PDF destination")
                    links += 1
            for font in page.get_fonts(full=True):
                xref, _, _, name = font[:4]
                if xref not in fonts:
                    require(xref > 0 and doc.extract_font(xref)[3], "Unembedded font " + name)
                    fonts[xref] = name
        require(fonts and links, "No embedded font or internal destination found")
        urls = {link["uri"] for page in doc for link in page.get_links() if link.get("uri")}
        expected = set(re.findall(r"\\href\{([^{}#]+)\}", src))
        for macro, base in [("arx","https://arxiv.org/abs/"), ("hexp","https://hexagonmath.org/abs/"),
                            ("zref","https://doi.org/10.5281/zenodo.")]:
            expected.update(base+i for i in re.findall(r"\\"+macro+r"\{([^}]+)\}", src))
        require(expected <= urls, "Missing PDF URIs: " + str(sorted(expected-urls)))
        require(set(['https://doi.org/10.1007/s11854-023-0320-1', 'https://arxiv.org/abs/2609.34675v7', 'https://arxiv.org/abs/2502.05973v2', 'https://arxiv.org/abs/2606.12927v1', 'https://github.com/openai/math/tree/42907c9e999cc00d6abe7a50bfc1023250edd1b9/preprints/Local-smoothing-for-the-Euclidean-wave-equation-October-25-2026']) <= urls, "Reference edition")
        require(doc.metadata.get("keywords") and "pdfTeX" in doc.metadata["producer"], "PDF metadata")
        result = dict(engine="pdfLaTeX",ascii_source=True,external_links=len(urls), main_statements=by_kind["main"], pages=len(doc), embedded_fonts=len(fonts), internal_links=links,
                      citations=len(items), warnings=0, box_diagnostics=0, sha256=sha(ROOT/PDF))
    local = ROOT.parent / PAPER
    if local.is_dir():
        for a,b in [("main.pdf", PDF),("main.log","scripts/compile.log"),("main.tex","main.tex")]:
            require(sha(local/a) == sha(ROOT/b), "Mismatch with local " + a)
    return result


def inspect_archive(required):
    sums = (ROOT / "SHA256SUMS").read_text("utf8").splitlines()
    expected = [sha(ROOT/name) + "  " + name for name in FILES]
    require(sums == expected, "SHA256SUMS does not match the distribution")
    package = ROOT / ARCHIVE
    if not package.exists():
        require(not required, "Missing source archive")
        return "SKIP (unpacked files checked against SHA256SUMS)"
    with zipfile.ZipFile(package) as z:
        names = z.namelist()
        require(names == FILES + ["SHA256SUMS"] and names[0] == PDF, "ZIP members or order")
        require(z.testzip() is None, "ZIP CRC")
        for name in names:
            require(z.read(name) == (ROOT/name).read_bytes(), "ZIP mismatch: " + name)
    return dict(members=len(names), first=names[0], sha256=sha(package))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--frozen-root", type=Path, help="External research archive to compare")
    ap.add_argument("--require-frozen", action="store_true")
    ap.add_argument("--require-zip", action="store_true")
    ap.add_argument("--list", action="store_true", help="List checked identities")
    args = ap.parse_args()
    require(__debug__, "Invoke Python without optimization")
    result = {"frozen_files": inspect_baseline(args.frozen_root, args.require_frozen),
              "cff": inspect_citation(), "pdf": inspect_paper(),
              "archive": inspect_archive(args.require_zip)}
    suites = run()
    counts = {k:len(v) for k,v in suites.items()}
    require(list(counts.values()) == EXPECTED_COUNTS, "Arithmetic suite coverage")
    result.update(arithmetic=counts, arithmetic_passed=sum(counts.values()))
    if args.list:
        result["identities"] = suites
    result["status"] = "PASS" if isinstance(result["frozen_files"],int) else "PASS (portable checks only)"
    print(json.dumps(result, ensure_ascii=False, indent=2, default=str))


if __name__ == "__main__":
    main()
