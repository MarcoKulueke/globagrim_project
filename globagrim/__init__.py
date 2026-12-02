import os

# Numba's OpenMP threading layer otherwise prints a deprecation notice
# ("OMP: Info #276: omp_set_nested routine deprecated") on first use, which
# is noise for users of the model; set KMP_WARNINGS yourself to override.
os.environ.setdefault("KMP_WARNINGS", "0")

from . import model  # noqa: E402
