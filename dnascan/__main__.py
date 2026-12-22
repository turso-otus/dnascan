"""Start the app:  python3 -m dnascan"""
from __future__ import annotations

import argparse
import os
import sys
import webbrowser
from typing import Mapping, Optional

from .server import make_server

MESSAGES = {
    "fi": {
        "port": "Porttia %d ei voitu avata: %s",
        "other_port": "Kokeile toista porttia: python3 -m dnascan --port 8766",
        "running": "DNA-tutkimusvertailu käynnissä: %s",
        "data": "Data pysyy tällä koneella hakemistossa %s",
        "stop": "Lopeta painamalla Ctrl+C.",
        "closing": "\nSuljetaan.",
    },
    "en": {
        "port": "Could not open port %d: %s",
        "other_port": "Try another port: python3 -m dnascan --port 8766",
        "running": "DNA research comparison is running: %s",
        "data": "Your data stays on this computer in the directory %s",
        "stop": "Press Ctrl+C to stop.",
        "closing": "\nClosing.",
    },
}


def system_lang(environ: Optional[Mapping[str, str]] = None) -> str:
    """Finnish when the system's language or region is Finnish (fi_FI, en_FI), otherwise English."""
    environ = os.environ if environ is None else environ
    for name in ("LC_ALL", "LC_MESSAGES", "LANG"):
        value = environ.get(name)
        if value:
            locale = value.split(".")[0].lower()
            return "fi" if locale.startswith("fi") or locale.endswith("_fi") else "en"
    return "en"


def main() -> int:
    parser = argparse.ArgumentParser(
        prog="dnascan", description="DNA-tutkimusvertailu / DNA research comparison")
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--data", default=os.path.join(os.getcwd(), "data"),
                        help="hakemisto, johon tietokanta ja ladatut lähteet tallennetaan / "
                             "directory for the database and the downloaded sources")
    parser.add_argument("--no-browser", action="store_true",
                        help="älä avaa selainta / do not open the browser")
    parser.add_argument("--lang", choices=("fi", "en"),
                        help="käyttöliittymän kieli / language of the page (default: the browser's)")
    args = parser.parse_args()
    say = MESSAGES[args.lang or system_lang()]

    os.makedirs(args.data, exist_ok=True)
    try:
        server = make_server(
            os.path.join(args.data, "dnascan.db"), os.path.join(args.data, "sources"), args.port
        )
    except OSError as err:
        print(say["port"] % (args.port, err), file=sys.stderr)
        print(say["other_port"], file=sys.stderr)
        return 1
    url = "http://127.0.0.1:%d/" % server.server_address[1]
    if args.lang:
        url += "?lang=" + args.lang  # the page remembers the choice
    print(say["running"] % url)
    print(say["data"] % args.data)
    print(say["stop"])
    if not args.no_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print(say["closing"])
    finally:
        server.server_close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
