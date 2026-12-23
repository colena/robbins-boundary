"""Reconstruct the verification ZIP offline using only the Python 3 standard library."""
from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
NAME = "Robbins_Transport_Package.zip"
EXPECTED = "ed909f302b926ca8ee25eb584ba76a106ecfe05214abf1faa89a460a1620a6d2"


def assemble():
    destination = ROOT / NAME
    if destination.exists():
        if sha256(destination.read_bytes()).hexdigest() != EXPECTED:
            raise SystemExit(f"{NAME} already exists with a different checksum. Move it before retrying.")
        print(f"Verified existing {NAME}")
        return
    digest = sha256()
    with NamedTemporaryFile(dir=ROOT, delete=False) as temp:
        path = Path(temp.name)
    try:
        with path.open("wb") as out:
            for i in range(31):
                part = ROOT / "package" / f"{NAME}.part-{i:02d}"
                if not part.is_file():
                    raise SystemExit(f"Missing {part.name}. Download the whole repository.")
                data = part.read_bytes()
                digest.update(data)
                out.write(data)
        if digest.hexdigest() != EXPECTED:
            raise SystemExit("ZIP checksum mismatch. Check the parts against SHA256SUMS.")
        with ZipFile(path) as archive:
            bad = archive.testzip()
            if bad:
                raise SystemExit(f"Failed ZIP integrity check for {bad}")
        path.rename(destination)
        print(f"Created and verified {NAME}")
        print(f"SHA-256  {EXPECTED}")
    finally:
        if path.exists():
            path.unlink()


if __name__ == "__main__":
    assemble()
