"""
How Nu − 1 and Re Pr grow with Ra and decay with Pr
===================================================

Top left: each fixed-Pr curve divided by its value at the smallest Ra, and by
(Ra/Ra_ref)^(1/3) for Nu − 1. Top right: each fixed-Ra curve divided by its value at
Pr = 1. Bottom: the local exponents of Nu − 1 (beta, alpha), with the low-Pr
Grossmann–Lohse exponents and 1/3 as guides. The second figure adds the Shishkina–Lohse
exponent with its log factor, 1/2 − 2/ln Ra; the third is the same layout for Re Pr
(gamma_4 and gamma_3 + 1).

Commands::

    python -m rbc.plots.growth_decay
    python -m rbc.plots.growth_decay --compensated
    python -m rbc.plots.growth_decay --q Re
"""
import tempfile

from rbc import style
from rbc.plots import growth_decay

style.KEEP_OPEN = True
out = tempfile.mkdtemp()
growth_decay.main(["--no-tex", "--out", out])
growth_decay.main(["--compensated", "--no-tex", "--out", out])
growth_decay.main(["--q", "Re", "--no-tex", "--out", out])
