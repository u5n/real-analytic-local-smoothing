"""Assemble the local ZIP with a fixed order and timestamp. No network operations."""
from pathlib import Path
import sys
import zipfile

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verify import ROOT, FILES, ARCHIVE, sha, inspect_paper, inspect_citation


def package():
    inspect_paper()
    inspect_citation()
    text = "".join(sha(ROOT/name) + "  " + name + "\n" for name in FILES)
    (ROOT/"SHA256SUMS").write_text(text, encoding="utf8", newline="\n")
    temp = ROOT/(ARCHIVE+".tmp")
    with zipfile.ZipFile(temp, "w") as z:
        for name in FILES + ["SHA256SUMS"]:
            info = zipfile.ZipInfo(name, date_time=(2026, 12, 23, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            z.writestr(info, (ROOT/name).read_bytes(),
                       compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    temp.replace(ROOT/ARCHIVE)
    print(sha(ROOT/ARCHIVE), ARCHIVE)


if __name__ == "__main__":
    package()
