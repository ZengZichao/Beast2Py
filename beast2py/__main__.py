"""Allow ``python -m beast2py`` as an alias for the ``beast2py`` console script.

The package shipped only ``beast2py.main``, so the conventional
``python -m beast2py`` answered "No module named beast2py.__main__". Both
entry points now call the same ``main()``.
"""

import sys

from .main import main

if __name__ == "__main__":
    sys.exit(main())
