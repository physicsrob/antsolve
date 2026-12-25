"""Synthetic systems for Numerical Green's Function writes and restarts."""

# The same rotated extension drives tag 40 after either save.
SINGLE = (
    b"CE Saved wire control\n"
    b"GW  1    7  0.125000  0.000000 -0.250000  0.125000  0.000000  0.250000  0.001000\n"
    b"GE\nFR  0    1    0    0     299.8\nWG\nEN\n"
)
MIRROR = SINGLE.replace(b"GE\n", b"GX  1  100\nGE\n")
ROTATED = (
    b"CE Saved wire control\nGF  1\n"
    b"GW 10    7  0.500000  0.250000 -0.200000  0.500000  0.250000  0.200000  0.000800\n"
    b"GR 10    4\nGE\nEX  0   40    4    0        1.\n"
    b"RP  0    3    2 1000       30.        0.       30.       45.\nEN\n"
)

DIPOLE = "CE Fixed source-free system\nGW 1 7 0 0 -.25 0 0 .25 .001\nGE\nFR 0 1 0 0 299.8\n"
FEED = "EX 0 1 4 0 1\nXQ\n"
SAVE = DIPOLE + "WG\nEN\n"
READ = "CE Restart\nGF\nGE\n" + FEED + "EN\n"

# Synthetic cards that read identically under both pinned profiles.
MONOPOLE = (
    b"CE Synthetic Green test\n"
    b"GW  1    9        0.        0.        0.        0.        0.       .25      .001\n"
    b"GE  1\nFR  0    1    0    0     299.8\n"
)
PARASITIC = b"GW  2    7        .2        0.       .05        .2        0.       .35      .001\n"
STRAIGHT = (
    b"CE Synthetic Green test\n"
    b"GW  1    9        0.        0.      -.25        0.        0.       .25      .001\n"
    b"GE\nFR  0    1    0    0     299.8\n"
)
FINITE = b"GN  0    0    0    0       13.      .005\n"
RESTART = b"CE Synthetic Green test\nGF\n"
DRIVE = b"EX  0    1    1    0        1.\nXQ\nEN\n"
CENTER = b"EX  0    1    5    0        1.\n"
NEAR = CENTER + (
    b"NE  0    2    1    1      .004      .002       .04        .1        0.        0.\nEN\n"
)
SHORT_KH = b"KH  0    0    0    0        .2\n"


def splice(first, second):
    return first.removesuffix(b"EN\n") + b"NX\n" + second
