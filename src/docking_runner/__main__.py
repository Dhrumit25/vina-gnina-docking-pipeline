"""Allow `python -m docking_runner` as a fallback entrypoint."""

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
