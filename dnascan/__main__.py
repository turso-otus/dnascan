"""Start the app:  python3 -m dnascan"""
from __future__ import annotations

import argparse
import os
import sys
import webbrowser

from .server import make_server


def main() -> int:
    parser = argparse.ArgumentParser(prog="dnascan", description="DNA-tutkimusvertailu")
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--data", default=os.path.join(os.getcwd(), "data"),
                        help="hakemisto, johon tietokanta ja ladatut lähteet tallennetaan")
    parser.add_argument("--no-browser", action="store_true", help="älä avaa selainta")
    args = parser.parse_args()

    os.makedirs(args.data, exist_ok=True)
    try:
        server = make_server(
            os.path.join(args.data, "dnascan.db"), os.path.join(args.data, "sources"), args.port
        )
    except OSError as err:
        print("Porttia %d ei voitu avata: %s" % (args.port, err), file=sys.stderr)
        print("Kokeile toista porttia: python3 -m dnascan --port 8766", file=sys.stderr)
        return 1
    url = "http://127.0.0.1:%d/" % server.server_address[1]
    print("DNA-tutkimusvertailu käynnissä: %s" % url)
    print("Data pysyy tällä koneella hakemistossa %s" % args.data)
    print("Lopeta painamalla Ctrl+C.")
    if not args.no_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nSuljetaan.")
    finally:
        server.server_close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
