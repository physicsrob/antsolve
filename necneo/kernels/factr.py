"""Historical NEC-2 pivot ordering for native files and diagnostics."""


def factr(block, *, permute_lower=False):
    """Doolittle elimination with squared-modulus, last-tie pivots.

    Input is in equation-by-unknown order. The ordinary layout keeps
    earlier lower columns in elimination order and returns one-based
    pivot rows. The permuted layout applies swaps to whole rows and
    returns the resulting one-based row order.
    """
    a = block.contiguous().clone()
    pivots = []
    n = len(a)
    order = list(range(n))
    for i in range(n):
        col = a[i:, i]
        magnitude = col.real.square() + col.imag.square()
        p = n - 1 - int(magnitude.flip(0).argmax())
        if a[p, i] == 0:
            raise ArithmeticError("zero pivot in FACTR")
        pivots.append(p + 1)
        if p != i:
            first = 0 if permute_lower else i
            a[[i, p], first:] = a[[p, i], first:]
            order[i], order[p] = order[p], order[i]
        a[i + 1 :, i] *= a[i, i].reciprocal()
        a[i + 1 :, i + 1 :].addcmul_(a[i + 1 :, i : i + 1], a[i : i + 1, i + 1 :], value=-1)
    return a, [j + 1 for j in order] if permute_lower else pivots
