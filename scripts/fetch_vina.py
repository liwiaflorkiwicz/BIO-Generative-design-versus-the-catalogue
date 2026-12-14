"""Download the AutoDock Vina binary for this platform.

The binary is not committed: it is platform-specific and ~1.2 MB.

    python scripts/fetch_vina.py
"""
import stat
import sys
import urllib.request
from pathlib import Path

VERSION = "1.2.7"
ASSET = {
    "win32": "vina_{v}_win.exe",
    "linux": "vina_{v}_linux_x86_64",
    "darwin": "vina_{v}_mac_x86_64",
}


def main() -> None:
    key = next((k for k in ASSET if sys.platform.startswith(k)), None)
    if key is None:
        raise SystemExit(f"no Vina asset known for platform {sys.platform}")
    name = ASSET[key].format(v=VERSION)
    url = (f"https://github.com/ccsb-scripps/AutoDock-Vina/releases/"
           f"download/v{VERSION}/{name}")

    dest_dir = Path(__file__).resolve().parent.parent / "docking" / "bin"
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = dest_dir / ("vina.exe" if key == "win32" else "vina")

    print(f"downloading {url}")
    urllib.request.urlretrieve(url, dest)
    dest.chmod(dest.stat().st_mode | stat.S_IEXEC)
    print(f"wrote {dest} ({dest.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
