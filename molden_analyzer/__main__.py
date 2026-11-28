"""Entry point for ``moleditpy -r molden_analyzer`` and ``python -m``."""

import sys

from .cli import main

sys.exit(main())
