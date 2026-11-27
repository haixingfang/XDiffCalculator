"""Launch XDiffCalculator from the repository root.

The application lives in the ``xdiffcalculator`` package. This shim keeps
``python app.py`` working from a checkout and gives PyInstaller a stable
entry script.
"""

from xdiffcalculator.app import main

if __name__ == '__main__':
    raise SystemExit(main())
