"""Fail with a readable message, not "illegal instruction", on CPUs too old for this wheel."""
from ._build_info import REQUIRED_CPU_FEATURES


def check_cpu(required=REQUIRED_CPU_FEATURES):
    if not required:
        return
    try:
        from numpy._core._multiarray_umath import __cpu_features__ as cpu
    except ImportError:  # numpy < 2
        from numpy.core._multiarray_umath import __cpu_features__ as cpu
    missing = [name for name in required if not cpu.get(name)]
    if missing:
        raise ImportError(
            f"This mofography wheel needs CPU features that are missing here: {', '.join(missing)}. "
            "Build from source instead: pip install --force-reinstall --no-cache-dir "
            "--no-binary mofography mofography (see the Install section of the README)."
        )
