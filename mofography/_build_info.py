"""CPU features the compiled backend needs.

Empty in git, so source builds run on any CPU. The release workflow overwrites
this file for wheels built with a newer instruction set.
"""
REQUIRED_CPU_FEATURES = ()
