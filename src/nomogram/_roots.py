# SPDX-FileCopyrightText: 2026 Miki
# SPDX-License-Identifier: BSD-3-Clause

"""Every root of an implicit equation, for each set of inputs, vectorised.

The unknown is sought in an interval the caller derives from objective
domains (VIM 2.48, note 1: h(Y, X1, ..., Xn) = 0, Y the output), and,
for each set of inputs, within bounds of its own (a relative bound of the
output, such as T_LC <= T_LM), taken exactly. The residual
h = left - right is sampled on a grid; each change of sign between two
finite samples, each exact zero and each edge of a region where the
residual is undefined gives a candidate; each candidate's bracket is
narrowed down to adjacent floating-point numbers by Chandrupatla's method
(Chandrupatla, T. R., 1997, A new hybrid quadratic/bisection algorithm
for finding the zero of a nonlinear function without using derivatives,
Advances in Engineering Software 28(3), 145-149,
doi:10.1016/S0965-9978(96)00051-8): inverse quadratic interpolation where
it is safe, halving otherwise, in the order of floats rather than at the
arithmetic middle. A candidate is kept as a root only where the residual
has collapsed there, to a millionth of its largest finite value at the
ends of the bracket: it stays as large across a jump between pieces, and
grows at a pole, which any bracketing method otherwise converges to. A
bracket cut from a cell at its critical point may start from residuals
already tiny (two roots near a sample of the grid): its candidate is
kept too where the residual has collapsed from its value at the ends of
the cell, if it is zero there to the precision of the data or within
twice its slope times the spacing of floats there, as a continuous
crossing is and a jump is not.

Where the caller gives the slope h_y, each cell of the grid where h keeps
its sign and h_y changes it, the last before an end or an edge included,
holds a critical point, sought by the same method on h_y (Rolle): where h
changes sign there, a root lies on either side, which finds two roots
closer than the grid's step. Where the slope jumps there instead of
collapsing (a kink of h, as at a junction that moves with an input, or a
pole of h, where h_y has one too), the point is taken all the same, each
side read at the float next to it, where h may jump too. The signs of h at
the ends of the cell, the point and those floats decide: each of the three
floats where h is zero to the precision of the data, and has collapsed
from the scale of the cell, is a root; roots next to each other are one,
simple where h has opposite signs on either side of them, double
otherwise, the sign beyond an end of the cell read past the band where h
is zero to the precision of the data (a simple root whose change of sign
lies at that end is the grid's or the next cell's, one whose band reaches
an end of the interval that end's); a bracket opens between two of those
five floats next to each other, neither a root, where h changes sign. A
root without a change of sign is a point where the residual is zero to
the precision of the data,

    |left - right| <= 8 eps size,

``size`` the sizes of the terms the caller gives (the partial derivatives
of h times the values of the inputs, coefficients and constants, plus the
terms of both members; |left| + |right| by default), ``eps`` the machine
epsilon (2.2e-16): an error of a few roundings in each term, data and
evaluation alike; a residual exactly 0 is zero whatever the size. The
criterion is applied at each critical point, where it gives a double root,
and at each finite end, where it gives a root, double where the critical
point beside it, inside or beyond the end, satisfies it too: that point is
extrapolated from the slope at the end and its change over a step of 2^-20
of the end's scale max(|y|, 1), where the curvatures over the step and
over half of it agree within a sixteenth, and every root in the band
around it where the residual stays that small is then that double root.
Two roots whose middle satisfies the criterion are one, valued at the end,
the exact zero of the grid or the critical point among them, in that
order, else at their middle, and double where it holds a critical point or
two changes of sign (an exact zero of the grid counting one, zeros at a
junction and the floats beside it one or two together, by the signs of h
around them): an end
beside one crossing is otherwise a simple root, the other root lying
beyond the end. A run of roots that holds both ends of the interval
searched, or two exact zeros of the grid where the slope is 0 too, is no
root but a stretch where the equation holds to the precision of the data.
One root, double or not, gives the value; none, several, such a stretch,
or a residual undefined inside a bracket give NaN, with the reason. How h
crosses zero at each root, rising or falling as the unknown grows, is read
on demand on its sign on either side, clear of that band.

Limits, by construction: two critical points in one cell of the grid (a
factor of 10^(1/16) on a geometric grid, a 63rd of a finite interval on
the linear one; its ends count, where the slope is exactly 0 at both),
and, without the slope, two roots in one cell and a double root, escape;
on an open interval, roots beyond 10^12 times the scale of the finite end
are not sought, nor, at the edge of a region where the residual is
undefined that is no bound of the caller's, a root closer to that edge
than the grids' resolution (10^-12 times the scale max(|x|, 1)); a root
closer than about 10^-9 of its value to a finite end of the interval,
where the criterion does not hold, may be lost, its bracket too narrow
there for the test of a jump below. A double root on a finite end counts
once where the curvatures over the step and over half of it differ by more
than a sixteenth (a kink, a pole, a residual that varies over less than
the step, as in a unit much larger than its scale), or where its critical
point or its band outgrows the step. A jump smaller than a millionth of
the residual's change across its bracket is taken for a root; a crossing
with an infinite slope, as steep as a cube root, may be taken for a jump
where no float gives an exact zero. A root beside a pole in its cell,
where the slope keeps its sign across the pole, escapes; so do a cell
where the search of a critical point meets an undefined slope (a cusp, its
slope 0/0 at its point), a minimum of |h| at a junction of pieces on the
grid where h is not exactly 0, and a root between two bounds of a row's
own that fall in one cell. The size of the terms does not see a
compensation buried under a function, such as the terms of an exponent,
nor a constant deep inside an expression.

No dependency beyond numpy, no global state.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from typing import Any

import numpy as np

#: Samples per decade of the geometric grids.
SAMPLES_PER_DECADE = 16

#: Decades the geometric grids span, from an anchor, relative to its scale.
DECADES = (-12, 12)

#: The finest offset of the grids, relative to the scale max(|x|, 1).
RESOLUTION = 10.0 ** DECADES[0]

#: Samples of the linear grid of a finite interval.
LINEAR_SAMPLES = 64

#: Largest number of residuals evaluated at once (rows times samples).
MAX_ELEMENTS = 1_000_000

#: How far the residual falls, from the ends of a bracket to a root.
COLLAPSE = 1e-6

#: Machine epsilons a residual zero to the precision of the data
#: allows, times the size of its terms.
CRITERION = 8.0

#: How many times that bound the residual must reach beside a root for its
#: sign there to tell the crossing: rounding alone may pass the bound a little.
CLEAR = 8.0

#: What the search found, for each set of inputs: one root, none, several,
#: a residual undefined inside the bracket of a root, a stretch where the
#: equation holds to the precision of the data.
ONE, NONE, SEVERAL, UNDETERMINED, CONTINUUM = 0, 1, 2, 3, 4

#: How left - right crosses zero at a root, as the unknown grows: from below
#: zero to above, from above to below, or touching it (a double root).
RISING, FALLING, TOUCHING = 1, -1, 0

_EPSILON = float(np.finfo(float).eps)

_INT64_MIN = np.int64(-(2**63))

Members = Callable[..., tuple[Any, Any]]


def grid(low: float, high: float, junctions: Iterable[float] = ()) -> np.ndarray:
    """Sample points of [low, high], ends included where finite.

    A linear grid and geometric grids anchored at each finite end (and at
    0 inside), offsets scaled by max(|anchor|, 1), so that roots near an
    end and roots of very different magnitudes are both reached; an open
    end is swept geometrically up to 10^12 times the scale of the anchor.
    The ``junctions`` of pieces inside are samples too, with the float on
    either side of each (:data:`RESOLUTION` away from one next to 0, where
    the floats are so small that powers of them vanish): h may jump there,
    and the root of a piece that ends at the junction lie anywhere up to it.
    """
    exponents = np.arange(
        DECADES[0], DECADES[1] + 1.0 / SAMPLES_PER_DECADE, 1.0 / SAMPLES_PER_DECADE
    )

    def geometric(anchor: float, direction: float) -> np.ndarray:
        return anchor + direction * max(abs(anchor), 1.0) * 10.0**exponents

    finite_low, finite_high = math.isfinite(low), math.isfinite(high)
    parts: list[np.ndarray] = []
    if finite_low:
        parts += [np.array([low]), geometric(low, 1.0)]
    if finite_high:
        parts += [np.array([high]), geometric(high, -1.0)]
    if finite_low and finite_high:
        parts.append(np.linspace(low, high, LINEAR_SAMPLES))
    if low < 0.0 < high:
        parts += [np.array([0.0]), geometric(0.0, 1.0), geometric(0.0, -1.0)]
    at = np.array([j for j in junctions if math.isfinite(j)], dtype=float)
    near = np.abs(at) < RESOLUTION
    parts += [
        at,
        np.where(near, at - RESOLUTION, np.nextafter(at, -np.inf)),
        np.where(near, at + RESOLUTION, np.nextafter(at, np.inf)),
    ]
    samples = np.unique(np.concatenate(parts))
    return samples[(samples >= low) & (samples <= high)]


def _key(x: np.ndarray) -> np.ndarray:
    """Floats as ordered integers: adjacent floats have adjacent keys."""
    i = np.asarray(x, dtype=np.float64).view(np.int64)
    return np.where(i < 0, _INT64_MIN - i, i)


def _value(key: np.ndarray) -> np.ndarray:
    i = np.where(key < 0, _INT64_MIN - key, key)
    return np.asarray(i, dtype=np.int64).view(np.float64)


def _midpoint(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """The float halfway between a and b in the order of floats.

    Down to adjacent floats in at most 64 halvings, whatever the scale: a
    root of 1e-200 in [-1, 1] is reached as one of 1.
    """
    ka, kb = _key(a), _key(b)
    return _value((ka >> 1) + (kb >> 1) + (ka & kb & 1))


def _residual(members: Members, x: np.ndarray, args: list[Any]) -> np.ndarray:
    with np.errstate(all="ignore"):
        left, right = members(x, *args)
        residual: np.ndarray = np.asarray(left, dtype=float) - np.asarray(
            right, dtype=float
        )
    return residual


def _finite_size(h: np.ndarray) -> np.ndarray:
    """|h|, 0 where h is not finite."""
    return np.where(np.isfinite(h), np.abs(h), 0.0)


def _narrow(
    members: Members,
    low: np.ndarray,
    high: np.ndarray,
    h_low: np.ndarray,
    h_high: np.ndarray,
    args: list[Any],
    scale: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Narrow brackets [low, high] down to adjacent floats (Chandrupatla, 1997).

    ``h_low`` and ``h_high``, the residuals at the ends, have opposite signs,
    or the bracket is one point, a zero, or, for the slope, one of them is
    exactly 0 (a sample of the grid); the residual must fall there to
    a millionth of the larger of them, or of ``scale`` where it is larger,
    a candidate kept by ``scale`` alone being flagged for the caller to
    check. Each step tries an inverse
    quadratic interpolation through the last three points, where
    Chandrupatla's criterion holds it safe, and halves the bracket in the
    order of floats otherwise (:func:`_midpoint`): halving is forced after
    two interpolations that did not halve the bracket, so that adjacent
    floats are reached within about three times 64 steps. Only the brackets
    still open are evaluated at each step.

    A bracket with an end where the residual is exactly 0 closes on that
    end, unless the residual changes sign again at the next float towards
    the other end (:func:`_off_zero_ends`).

    Returns the point found in each, whether it is kept as a root (the
    residual collapsed there, or exactly 0: not a pole nor a jump), whether
    the residual was undefined inside, and whether the point is kept by
    ``scale`` alone.
    """
    low, high, h_low, h_high, at_end = _off_zero_ends(
        members, low, high, h_low, h_high, args
    )
    # The largest finite residual at the ends: a pole sampled exactly
    # gives no scale.
    ends = np.maximum(_finite_size(h_low), _finite_size(h_high))
    start = ends if scale is None else np.maximum(ends, scale)
    # The ends of each bracket once closed, and why it closed.
    end_a, end_b = high.copy(), low.copy()
    end_fa, end_fb = h_high.copy(), h_low.copy()
    undefined = np.zeros(low.shape, dtype=bool)
    exact = at_end.copy()
    # The brackets still open: Chandrupatla's points, a the newest, b the
    # other end of the bracket, c the previous a.
    index = np.arange(low.size)
    a, b, c = high.copy(), low.copy(), high.copy()
    fa, fb, fc = h_high.copy(), h_low.copy(), h_high.copy()
    interpolate = np.zeros(low.shape, dtype=bool)
    t = np.full(low.shape, 0.5)
    slow = np.zeros(low.shape, dtype=np.int64)
    lower, upper = np.minimum(a, b), np.maximum(a, b)
    middle = _midpoint(lower, upper)
    open_ = (middle != lower) & (middle != upper) & ~at_end
    for _ in range(4 * 66):  # pragma: no branch
        if not open_.all():
            # Close the brackets done: adjacent floats, an exact zero, or a
            # residual undefined inside.
            done = index[~open_]
            end_a[done], end_b[done] = a[~open_], b[~open_]
            end_fa[done], end_fb[done] = fa[~open_], fb[~open_]
            index, a, b, c = index[open_], a[open_], b[open_], c[open_]
            fa, fb, fc = fa[open_], fb[open_], fc[open_]
            interpolate, t, slow = interpolate[open_], t[open_], slow[open_]
            lower, upper, middle = lower[open_], upper[open_], middle[open_]
        if not index.size:
            break
        with np.errstate(all="ignore"):
            trial = a + t * (b - a)
        use = interpolate & (slow < 2) & (trial > lower) & (trial < upper)
        x = np.where(use, trial, middle)
        fx = _residual(members, x, [v[index] for v in args])
        # An infinite residual has a sign (a pole); NaN has none.
        nan = np.isnan(fx)
        undefined[index[nan]] = True
        zero = fx == 0
        exact[index[zero]] = True
        moved = ~nan & ~zero
        same = moved & (np.sign(fx) == np.sign(fa))
        other = moved & ~same
        width = upper - lower
        # Same sign as a: c takes a. Otherwise c takes b, and b takes a.
        c = np.where(same, a, np.where(other, b, c))
        fc = np.where(same, fa, np.where(other, fb, fc))
        b = np.where(other, a, np.where(zero, x, b))
        fb = np.where(other, fa, np.where(zero, 0.0, fb))
        a = np.where(nan, a, x)
        fa = np.where(nan, fa, fx)
        halved = np.abs(b - a) <= 0.5 * width
        slow = np.where(moved & use & ~halved, slow + 1, np.where(moved, 0, slow))
        with np.errstate(all="ignore"):
            xi = (a - b) / (c - b)
            phi = (fa - fb) / (fc - fb)
            interpolate = (phi**2 < xi) & ((1 - phi) ** 2 < 1 - xi)
            t = fa / (fb - fa) * fc / (fb - fc) + (c - a) / (b - a) * fa / (
                fc - fa
            ) * fb / (fc - fb)
        interpolate &= np.isfinite(t)
        lower, upper = np.minimum(a, b), np.maximum(a, b)
        middle = _midpoint(lower, upper)
        open_ = moved & (middle != lower) & (middle != upper)
    root = np.where(np.abs(end_fa) <= np.abs(end_fb), end_a, end_b)
    with np.errstate(invalid="ignore"):
        end = np.maximum(np.abs(end_fa), np.abs(end_fb))
    collapsed = exact | (end <= COLLAPSE * ends)
    kept = collapsed | (end <= COLLAPSE * start)
    return root, kept, undefined, kept & ~collapsed


def _off_zero_ends(
    members: Members,
    low: np.ndarray,
    high: np.ndarray,
    h_low: np.ndarray,
    h_high: np.ndarray,
    args: list[Any],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """The brackets with an end where the residual is exactly 0, and where
    the root is that end.

    Such brackets are those of the slope, exactly 0 at a sample of the
    grid where a critical point is sought; no bracket of the residual has
    one zero end. No interpolation lands on an end, and halving towards it
    would take some 60 steps. The end is the root unless the residual
    changes sign again at the next float towards the other end: the
    bracket then starts from that float (a critical point inside the
    cell).
    """
    at_end = (h_low == 0) | (h_high == 0)
    one = at_end & (h_low != h_high)
    if not one.any():
        return low, high, h_low, h_high, at_end
    low, high, h_low, h_high = (v.copy() for v in (low, high, h_low, h_high))
    rows = np.flatnonzero(one)
    from_low = h_low[rows] == 0
    end = np.where(from_low, low[rows], high[rows])
    other = np.where(from_low, high[rows], low[rows])
    h_other = np.where(from_low, h_high[rows], h_low[rows])
    probe = np.nextafter(end, other)
    h_probe = _residual(members, probe, [v[rows] for v in args])
    with np.errstate(invalid="ignore"):
        again = np.sign(h_probe) * np.sign(h_other) < 0
    for side, ends, residuals in ((from_low, low, h_low), (~from_low, high, h_high)):
        moved = again & side
        ends[rows[moved]] = probe[moved]
        residuals[rows[moved]] = h_probe[moved]
    at_end[rows[again]] = False
    return low, high, h_low, h_high, at_end


def _edges(
    members: Members, x_in: np.ndarray, x_out: np.ndarray, args: list[Any]
) -> np.ndarray:
    """The last point where the residual is defined, from x_in towards x_out.

    Sought to the resolution of the grids, 10^-12 times max(|x|, 1), not
    to adjacent floats: closer to a pole, an overflowing expression gives
    noise, whose sign is no crossing (IFS 3.25 as L tends to 0).
    """
    for _ in range(66):  # pragma: no branch
        middle = _midpoint(np.minimum(x_in, x_out), np.maximum(x_in, x_out))
        scale = np.maximum(np.maximum(np.abs(x_in), np.abs(x_out)), 1.0)
        wide = np.abs(x_out - x_in) > RESOLUTION * scale
        active = (middle != x_in) & (middle != x_out) & wide
        if not active.any():
            break
        defined = ~np.isnan(_residual(members, middle, args))
        x_in = np.where(active & defined, middle, x_in)
        x_out = np.where(active & ~defined, middle, x_out)
    return x_in


@dataclass(frozen=True)
class Roots:
    """What the search found, for each set of inputs.

    Attributes
    ----------
    value : numpy.ndarray
        The root where there is exactly one, a double root counting once;
        NaN elsewhere.
    status : numpy.ndarray of int
        :data:`ONE`, :data:`NONE`, :data:`SEVERAL`, :data:`UNDETERMINED` or
        :data:`CONTINUUM`.
    every : numpy.ndarray
        Every root, ascending, along a last axis padded with NaN; a stretch
        where the equation holds is none.
    double : numpy.ndarray of bool
        Whether each root of ``every`` is a double root.
    crossing : numpy.ndarray or None
        How left - right crosses zero at each root of ``every``:
        :data:`RISING`, :data:`FALLING`, or :data:`TOUCHING` for a double
        root; NaN where it is not known. None unless asked for.
    """

    value: np.ndarray
    status: np.ndarray
    every: np.ndarray
    double: np.ndarray
    crossing: np.ndarray | None = None


@dataclass(frozen=True)
class _Equation:
    """The functions of an equation, ``f(y, *inputs)``. Those of the
    search take two more arguments, the bounds of each set of inputs,
    beyond which they are NaN."""

    members: Members
    slope: Callable[..., Any] | None
    size: Callable[..., Any] | None

    def bounded(self, y: Any, *args: Any) -> tuple[Any, Any]:
        """The members, NaN beyond the bounds."""
        *values, low, high = args
        left, right = self.members(y, *values)
        beyond = ~((y >= low) & (y <= high))
        return np.where(beyond, np.nan, left), np.where(beyond, np.nan, right)

    def bounded_slope(self, y: Any, *args: Any) -> tuple[Any, Any]:
        """The slope h_y and 0, NaN beyond the bounds."""
        assert self.slope is not None
        *values, low, high = args
        beyond = ~((y >= low) & (y <= high))
        with np.errstate(all="ignore"):
            slope = np.asarray(self.slope(y, *values), dtype=float)
        return np.where(beyond, np.nan, slope), np.zeros(np.shape(beyond))

    def criterion(self, x: np.ndarray, args: list[Any]) -> tuple[Any, Any]:
        """The residual at x, and where it is zero to the precision of the
        data: exactly 0, or within 8 machine epsilons of the size of its
        terms, both finite."""
        residual, tolerance = self.tolerance(x, args)
        with np.errstate(invalid="ignore"):
            zero = (residual == 0) | (np.abs(residual) <= tolerance)
        return residual, zero

    def tolerance(self, x: np.ndarray, args: list[Any]) -> tuple[Any, Any]:
        """The residual at x, and the bound of its magnitude within which it
        is zero to the precision of the data: 8 machine epsilons of the size
        of its terms, NaN where they are not finite (only an exact 0 is then
        zero)."""
        with np.errstate(all="ignore"):
            left, right = self.bounded(x, *args)
            left = np.broadcast_to(np.asarray(left, dtype=float), x.shape)
            right = np.broadcast_to(np.asarray(right, dtype=float), x.shape)
            residual = left - right
            if self.size is None:
                size = np.abs(left) + np.abs(right)
            else:
                size = np.broadcast_to(
                    np.asarray(self.size(x, *args[:-2]), dtype=float), x.shape
                )
            # An infinite member or size proves nothing, but an exact zero
            # needs no scale (a size of 0 times an infinite partial).
            tolerance = np.where(np.isfinite(size), CRITERION * _EPSILON * size, np.nan)
        return residual, tolerance


@dataclass
class _Found:
    """Candidate roots of a block of rows, and the brackets left to narrow."""

    rows: list[Any]
    values: list[Any]
    weight: list[Any]
    end: list[Any]
    critical: list[Any]
    zero: list[Any]
    flat: list[Any]

    def add(
        self,
        rows: Any,
        values: Any,
        weight: Any,
        *,
        end: bool = False,
        critical: Any = False,
        zero: bool = False,
        flat: Any = False,
    ) -> None:
        """Candidates: ``weight`` changes of sign each (2 for a double root,
        0 for an end), at an end, a critical point, an exact zero, one where
        the slope is 0 too (or unknown)."""
        rows = np.asarray(rows, dtype=np.int64)
        self.rows.append(rows)
        self.values.append(np.asarray(values, dtype=float))
        self.weight.append(
            np.broadcast_to(np.asarray(weight, dtype=np.int64), rows.shape)
        )
        for store, flag in (
            (self.end, end),
            (self.critical, critical),
            (self.zero, zero),
        ):
            store.append(np.broadcast_to(np.asarray(flag, dtype=bool), rows.shape))
        self.flat.append(np.broadcast_to(np.asarray(flat, dtype=bool), rows.shape))


def _cells(slope_a: Any, slope_b: Any, h_a: Any, h_b: Any) -> Any:
    """Where a critical point is sought: h defined and of one sign at both
    ends of a cell (one of them may be 0), h_y of opposite signs or 0 at one
    end (a double root on a sample of the grid, where h_y is exactly 0)."""
    with np.errstate(invalid="ignore"):
        return (
            ~np.isnan(h_a)
            & ~np.isnan(h_b)
            & (np.sign(h_a) * np.sign(h_b) >= 0)
            & ((h_a != 0) | (h_b != 0))
            & (np.sign(slope_a) * np.sign(slope_b) <= 0)
            & ((slope_a != 0) | (slope_b != 0))
        )


#: A bracket or a cell: rows, ends, residuals at the ends (and, for a
#: cell, the slopes at the ends).
_Pieces = list[tuple[Any, ...]]


def _block(
    equation: _Equation, samples: np.ndarray, args: list[Any]
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Every root of a block of rows: their rows, values and whether each is
    double, the rows with a residual undefined inside a bracket, and those
    with a stretch where the equation holds."""
    n, m = args[0].size, samples.size
    x = np.broadcast_to(samples, (n, m))
    column = [a[:, None] for a in args]
    h = _residual(equation.bounded, x, column)
    finite = ~np.isnan(h)
    sign = np.sign(h)
    found = _Found([], [], [], [], [], [], [])
    brackets: _Pieces = []
    cells: _Pieces = []
    with np.errstate(invalid="ignore"):
        change = finite[:, :-1] & finite[:, 1:] & (sign[:, :-1] * sign[:, 1:] < 0)
    r, j = np.nonzero(change)
    # Between a junction and the float beside it, nothing is left to narrow
    # and the residual cannot collapse: the precision of the data alone tells
    # a crossing from a jump (the scale of the bracket set aside, infinite).
    beside = samples[j + 1] == np.nextafter(samples[j], np.inf)
    scale = np.where(beside, np.inf, 0.0)
    brackets.append((r, samples[j], samples[j + 1], h[r, j], h[r, j + 1], scale))
    slope = None
    if equation.slope is not None:
        slope = _residual(equation.bounded_slope, x, column)
        r, j = np.nonzero(_cells(slope[:, :-1], slope[:, 1:], h[:, :-1], h[:, 1:]))
        cells.append(
            (
                r,
                samples[j],
                samples[j + 1],
                h[r, j],
                h[r, j + 1],
                slope[r, j],
                slope[r, j + 1],
            )
        )
    # An exact zero of the grid: a root, double only with a critical point
    # beside it (another root may lie in the next cell); flat where the
    # slope is 0 there too, or unknown.
    r, j = np.nonzero(finite & (h == 0))
    flat = np.ones(r.size, dtype=bool) if slope is None else slope[r, j] == 0
    weight = _weights(equation, args, r, samples[j])
    found.add(r, samples[j], weight, zero=True, flat=flat & (weight > 0))
    r, j = np.nonzero(finite[:, :-1] != finite[:, 1:])
    if r.size:
        _edge_cells(
            equation, samples, (h, slope), finite, args, (r, j), brackets, cells
        )
    if cells:
        _critical(equation, args, cells, brackets, found)
    undetermined = np.zeros(n, dtype=bool)
    rows = np.concatenate([b[0] for b in brackets])
    if rows.size:
        root, kept, undefined, by_scale = _narrow(
            equation.bounded,
            np.concatenate([b[1] for b in brackets]),
            np.concatenate([b[2] for b in brackets]),
            np.concatenate([b[3] for b in brackets]),
            np.concatenate([b[4] for b in brackets]),
            [a[rows] for a in args],
            np.concatenate([np.broadcast_to(b[5], b[0].shape) for b in brackets]),
        )
        # Kept from the scale of its cell alone: a jump may have collapsed
        # that far. A root is zero to the precision of the data, or within
        # twice its slope times the spacing of floats there, where the size
        # misses how ill-conditioned it is (a pair of roots, its centre a
        # literal or under exp); a jump is neither.
        check = np.flatnonzero(by_scale & ~undefined)
        if check.size:
            near = [a[rows[check]] for a in args]
            h_root, zero = equation.criterion(root[check], near)
            if equation.slope is not None:
                slope = _residual(equation.bounded_slope, root[check], near)
                spacing = np.spacing(np.abs(root[check]))
                with np.errstate(invalid="ignore"):
                    zero |= np.abs(h_root) <= 2 * np.abs(slope) * spacing
            kept[check[~zero]] = False
        accepted = kept & ~undefined
        found.add(rows[accepted], root[accepted], 1)
        undetermined[rows[undefined]] = True
    # An end where the residual is zero to the precision of the data:
    # double where the critical point beside it is zero there too, and then
    # one root with every candidate where the residual stays that small
    # around that point (the other root of the pair, the point itself).
    reach = (np.full(n, -np.inf), np.full(n, np.inf))
    for side, (end, inward) in enumerate(((args[-2], 1.0), (args[-1], -1.0))):
        r = np.flatnonzero(np.isfinite(end))
        h_end, tolerance = equation.tolerance(end[r], [a[r] for a in args])
        with np.errstate(invalid="ignore"):
            zero = (h_end == 0) | (np.abs(h_end) <= tolerance)
        r, y = r[zero], end[r][zero]
        tangent: Any = False
        if equation.slope is not None and r.size:
            tangent, extent = _tangent_at_end(
                equation, [a[r] for a in args], y, inward, h_end[zero], tolerance[zero]
            )
            reach[side][r[tangent]] = y[tangent] + inward * extent[tangent]
        found.add(r, y, 0, end=True, critical=tangent)
    rows, values, double, stretches = _merge(equation, args, found, reach)
    continuum = np.zeros(n, dtype=bool)
    continuum[stretches] = True
    return rows, values, double, undetermined, continuum


def _weights(
    equation: _Equation, args: list[Any], rows: np.ndarray, values: np.ndarray
) -> np.ndarray:
    """The changes of sign each exact zero of the grid counts for: one, but
    for zeros at floats next to each other (at a junction and beside it),
    which are one root: its first counts one where h has opposite signs on
    either side of them, two where it has the same, the others none."""
    weight = np.ones(rows.size, dtype=np.int64)
    again = np.zeros(rows.size, dtype=bool)
    again[1:] = (rows[1:] == rows[:-1]) & (
        values[1:] == np.nextafter(values[:-1], np.inf)
    )
    if again.any():
        weight[again] = 0
        first = np.flatnonzero(again & ~np.append(False, again[:-1])) - 1
        last = np.flatnonzero(again & ~np.append(again[1:], False))
        near = [a[rows[first]] for a in args]
        step = np.spacing(np.abs(values[first]))
        before, _ = _sign_beyond(equation, near, values[first], -1.0, step)
        after, _ = _sign_beyond(equation, near, values[last], 1.0, step)
        with np.errstate(invalid="ignore"):
            weight[first[before * after > 0]] = 2
    return weight


def _sign_beyond(
    equation: _Equation,
    inputs: list[Any],
    start: np.ndarray,
    toward: float,
    step: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """The sign of h past the band where it is zero to the precision of the
    data: at the first of 1, 2, 4... steps from ``start``, up to 2**63 of
    them, where it is not, a step past an end of the row's interval brought
    back to that end. NaN where there is none, or h is undefined on the
    way; also whether the band reaches that end."""
    sign = np.full(start.shape, np.nan)
    past = np.zeros(start.shape, dtype=bool)
    pending = np.arange(start.size)
    for _ in range(64):
        if not pending.size:
            break
        near = [v[pending] for v in inputs]
        beyond = start[pending] + toward * step[pending]
        out = ~((beyond >= near[-2]) & (beyond <= near[-1]))
        beyond = np.minimum(np.maximum(beyond, near[-2]), near[-1])
        residual, zero = equation.criterion(beyond, near)
        past[pending[out & zero]] = True
        sign[pending[~zero]] = np.sign(residual[~zero])
        step = 2.0 * step
        pending = pending[zero & ~out]
    return sign, past


def _side_of(
    equation: _Equation,
    inputs: list[Any],
    start: np.ndarray,
    toward: float,
    step: np.ndarray,
) -> np.ndarray:
    """The sign of h on one side of a root: at the first of 1, 2, 4... steps
    from ``start`` where |h| is :data:`CLEAR` times the bound within which
    it is zero to the precision of the data, or, short of one before the end
    of the row's interval (a root close to the next), at the step where it
    is the largest beside that bound. NaN where every step is within it."""
    sign = np.full(start.shape, np.nan)
    largest = np.ones(start.shape)
    pending = np.arange(start.size)
    for _ in range(64):
        if not pending.size:
            break
        near = [v[pending] for v in inputs]
        beyond = start[pending] + toward * step[pending]
        out = ~((beyond >= near[-2]) & (beyond <= near[-1]))
        beyond = np.minimum(np.maximum(beyond, near[-2]), near[-1])
        residual, tolerance = equation.tolerance(beyond, near)
        with np.errstate(all="ignore"):
            # Without a bound, only an exact 0 is zero.
            ratio = np.where(residual == 0, 0.0, np.abs(residual) / tolerance)
        ratio = np.where(np.isnan(ratio) & ~np.isnan(residual), np.inf, ratio)
        larger = ratio > largest[pending]
        sign[pending[larger]] = np.sign(residual[larger])
        largest[pending[larger]] = ratio[larger]
        step = 2.0 * step
        # An undefined residual ends the walk: what lies past it is another
        # piece of h.
        pending = pending[~out & (ratio < CLEAR)]
    return sign


def _crossings(
    equation: _Equation, args: list[Any], every: np.ndarray, double: np.ndarray
) -> np.ndarray:
    """How h crosses zero at each root of ``every`` (rows of ascending roots
    padded with NaN): :data:`RISING`, from below 0 to above as y grows,
    :data:`FALLING`, or :data:`TOUCHING` at a double root. Read on the signs
    of h on either side, clear of the band where it is zero to the precision
    of the data and no further than halfway to the next root, rather than on
    its slope, which is 0 at a triple root and jumps at a kink; on one side
    only for a root on an end of the interval. NaN where neither is known."""
    rows, column = np.nonzero(np.isfinite(every))
    crossing = np.full(every.shape, np.nan)
    if not rows.size:
        return crossing
    roots = every[rows, column]
    near = [v[rows] for v in args]
    halves = 0.5 * (every[:, :-1] + every[:, 1:])
    below = np.concatenate([args[-2][:, None], halves], axis=1)[rows, column]
    above = np.concatenate([halves, args[-1][:, None]], axis=1)[rows, column]
    # Beyond the last root of a row, the padding leaves no half-way point.
    above = np.where(np.isnan(above), near[-1], above)
    near[-2:] = [below, above]
    step = np.spacing(np.maximum(np.abs(roots), RESOLUTION))
    before = _side_of(equation, near, roots, -1.0, step)
    after = _side_of(equation, near, roots, 1.0, step)
    before = np.where(np.isnan(before), -after, before)
    after = np.where(np.isnan(after), -before, after)
    side = np.where(before == after, float(TOUCHING), after)
    crossing[rows, column] = np.where(double[rows, column], float(TOUCHING), side)
    return crossing


def _tangent_at_end(
    equation: _Equation,
    args: list[Any],
    y: np.ndarray,
    inward: float,
    h_end: np.ndarray,
    tolerance: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Where a root on an end of the interval is double: the critical point
    beside it, inside or beyond the end, is zero to the precision of the
    data. Rounding alone may put it on either side of the end, so that the
    search of the cells sees it or not (a mixing line tangent to a curve at
    the ambient point): it is extrapolated from the slope at the end and its
    change over a short step inside, h being h_end - h_y^2 / (2 h_yy)
    there. The curvature is trusted only where it holds over that step: the
    same over half of it (no kink, no pole, a scale of variation longer than
    the step), the critical point and the band around it where the residual
    is within the tolerance inside the step. Also how far inside that band
    reaches, 0 where the root is not double."""
    low, high = args[-2], args[-1]
    width = np.where(np.isfinite(high - low), 0.5 * (high - low), np.inf)
    step = np.minimum(2.0**-20 * np.maximum(np.abs(y), 1.0), width)
    slope = _residual(equation.bounded_slope, y, args)
    halfway = _residual(equation.bounded_slope, y + inward * (0.5 * step), args)
    further = _residual(equation.bounded_slope, y + inward * step, args)
    with np.errstate(all="ignore"):
        over_step = (further - slope) * inward / step
        over_half = (halfway - slope) * inward / (0.5 * step)
        # Richardson: the curvature at the end, to the second order.
        curvature = 2.0 * over_half - over_step
        extreme = h_end - slope * slope / (2.0 * curvature)
        # The critical point, inward of the end, and the half-width of the
        # band around it where |h| stays within the tolerance, twice over.
        critical = -slope * inward / curvature
        allowed = np.fmax(tolerance, 0.0) + np.abs(extreme)
        band = np.sqrt(2.0 * allowed / np.abs(curvature))
        extent = np.maximum(critical, 0.0) + 2.0 * band
        tangent = np.asarray(
            (step > 0)
            & np.isfinite(extreme)
            & ((extreme == 0) | (np.abs(extreme) <= tolerance))
            & (np.abs(over_step - over_half) <= np.abs(curvature) / 16.0)
            & (np.abs(critical) <= step)
            & (extent <= step)
        )
    return tangent, np.where(tangent, extent, 0.0)


def _edge_cells(
    equation: _Equation,
    samples: np.ndarray,
    sampled: tuple[np.ndarray, np.ndarray | None],
    finite: np.ndarray,
    args: list[Any],
    edges: tuple[Any, Any],
    brackets: _Pieces,
    cells: _Pieces,
) -> None:
    """The brackets and cells at the edges of a region where the residual is
    undefined: its last defined point may lie beyond a root (sqrt(3 - y) =
    0.1). A bound of the row's own between the two samples is that point,
    exactly."""
    h, slope = sampled
    r, j = edges
    inside = finite[r, j]
    j_in = np.where(inside, j, j + 1)
    x_in = samples[j_in]
    x_out = np.where(inside, samples[j + 1], samples[j])
    rows_args = [a[r] for a in args]
    bound = np.where(x_out > x_in, rows_args[-1], rows_args[-2])
    near = (bound >= np.minimum(x_in, x_out)) & (bound <= np.maximum(x_in, x_out))
    h_edge = np.full(r.shape, np.nan)
    if near.any():
        h_edge[near] = _residual(
            equation.bounded, bound[near], [a[near] for a in rows_args]
        )
    exact = ~np.isnan(h_edge)
    x_edge = np.where(exact, bound, x_in)
    rest = ~exact
    if rest.any():
        rest_args = [a[rest] for a in rows_args]
        x_edge[rest] = _edges(equation.bounded, x_in[rest], x_out[rest], rest_args)
        h_edge[rest] = _residual(equation.bounded, x_edge[rest], rest_args)
    h_in = h[r, j_in]
    with np.errstate(invalid="ignore"):
        opposite = np.sign(h_edge) * np.sign(h_in) < 0
    # A sample already zero is counted as such, not again here.
    crossing = ~np.isnan(h_edge) & (h_in != 0) & (opposite | (h_edge == 0))
    # A zero at the edge is a bracket of one point.
    at_zero = h_edge == 0
    edge_first = x_edge < x_in
    low_end = np.where(at_zero, x_edge, np.minimum(x_in, x_edge))
    high_end = np.where(at_zero, x_edge, np.maximum(x_in, x_edge))
    h_low = np.where(at_zero, 0.0, np.where(edge_first, h_edge, h_in))
    h_high = np.where(at_zero, 0.0, np.where(edge_first, h_in, h_edge))
    c = crossing
    brackets.append((r[c], low_end[c], high_end[c], h_low[c], h_high[c], 0.0))
    if slope is None:
        return
    # The last cell before the edge, where h keeps its sign.
    slope_edge = np.full(r.shape, np.nan)
    moved = x_edge != x_in
    if moved.any():
        slope_edge[moved] = _residual(
            equation.bounded_slope, x_edge[moved], [a[moved] for a in rows_args]
        )
    slope_in = slope[r, j_in]
    first = (
        np.where(edge_first, h_edge, h_in),
        np.where(edge_first, slope_edge, slope_in),
    )
    second = (
        np.where(edge_first, h_in, h_edge),
        np.where(edge_first, slope_in, slope_edge),
    )
    c = moved & _cells(first[1], second[1], first[0], second[0])
    cells.append(
        (
            r[c],
            np.minimum(x_in, x_edge)[c],
            np.maximum(x_in, x_edge)[c],
            first[0][c],
            second[0][c],
            first[1][c],
            second[1][c],
        )
    )


def _critical(
    equation: _Equation,
    args: list[Any],
    cells: _Pieces,
    brackets: _Pieces,
    found: _Found,
) -> None:
    """The critical point of each cell where h keeps its sign and h_y
    changes it (Rolle): a double root where the criterion holds there, two
    brackets where h changes sign there; where the slope jumps there, the
    roots and brackets of :func:`_across_a_jump`."""
    rows, a, b, h_a, h_b, slope_a, slope_b = (
        np.concatenate([c[k] for c in cells]) for k in range(7)
    )
    if not rows.size:
        return
    point, kept, undefined, _ = _narrow(
        equation.bounded_slope, a, b, slope_a, slope_b, [v[rows] for v in args]
    )
    good = ~undefined & ~np.isnan(point)
    rows, a, b, h_a, h_b, point, kept = (
        v[good] for v in (rows, a, b, h_a, h_b, point, kept)
    )
    inputs = [v[rows] for v in args]
    # The residual may fall from the scale of the cell, where it is zero
    # to the precision of the data: where a root lies near a sample, both
    # ends of its bracket are already small (a pair a few hundred ulps
    # apart). A pole sampled exactly gives no scale.
    scale = np.maximum(_finite_size(h_a), _finite_size(h_b))
    smooth = np.flatnonzero(kept)
    h_point, zero = equation.criterion(point[smooth], [v[smooth] for v in inputs])
    found.add(rows[smooth[zero]], point[smooth[zero]], 2, critical=True)
    # Two brackets where h changes sign there: an infinite residual has a
    # sign (a pole), NaN has none.
    for low, high, h_low, h_high in (
        (a[smooth], point[smooth], h_a[smooth], h_point),
        (point[smooth], b[smooth], h_point, h_b[smooth]),
    ):
        with np.errstate(invalid="ignore"):
            side = ~zero & (low < high) & (np.sign(h_low) * np.sign(h_high) < 0)
        brackets.append(
            (
                rows[smooth[side]],
                low[side],
                high[side],
                h_low[side],
                h_high[side],
                scale[smooth[side]],
            )
        )
    jump = np.flatnonzero(~kept)
    if jump.size:
        _across_a_jump(
            equation,
            [v[jump] for v in inputs],
            (rows[jump], a[jump], b[jump], h_a[jump], h_b[jump], point[jump]),
            scale[jump],
            brackets,
            found,
        )


def _across_a_jump(
    equation: _Equation,
    inputs: list[Any],
    cell: tuple[Any, ...],
    scale: Any,
    brackets: _Pieces,
    found: _Found,
) -> None:
    """The roots and brackets of cells whose slope jumps at their critical
    point instead of collapsing: a kink of h, as at a junction that moves
    with an input, or a pole of h, where h_y has one too.

    h may jump there too: the signs of h are read at the ends of the cell,
    the point and the floats beside it. Each of the three where h is zero
    to the precision of the data, and has collapsed from the scale of the
    cell (at a pole of h, the size of the terms grows with h), is a root;
    roots next to each other are one, at the float where |h| is least,
    simple where h has opposite signs on either side of them, double
    otherwise (a V that touches 0, or a side without a value). A bracket
    opens between two floats next to each other in that order, neither a
    root, where h changes sign (a V that dips below 0 within a float gives
    two roots, a float apart, which the merge makes one double root where
    their middle is zero to the precision of the data).

    Roots that reach an end of the cell, a sample of the grid, take the
    sign of h beyond it: at the first of 1, 2, 4... spacings of the floats
    at the larger end of the cell out, up to 2**63 of them, where h is not
    zero to the precision of the data, a step past an end of the row's
    interval brought back to that end (none further, or a value undefined
    on the way: a side without a value, the root double). A simple one
    whose change of sign lies at that end or beyond, which the grid or the
    next cell counts already, is left to them; one whose band of zeros
    reaches an end of the row's interval, to the root of that end and the
    grid.
    """
    rows, a, b, h_a, h_b, point = cell
    left = np.maximum(np.nextafter(point, -np.inf), a)
    right = np.minimum(np.nextafter(point, np.inf), b)
    h_left, zero_left = equation.criterion(left, inputs)
    h_point, zero_point = equation.criterion(point, inputs)
    h_right, zero_right = equation.criterion(right, inputs)
    x = np.stack((a, left, point, right, b), axis=1)
    h = np.stack((h_a, h_left, h_point, h_right, h_b), axis=1)
    root = np.zeros(h.shape, dtype=bool)
    with np.errstate(invalid="ignore"):
        root[:, 1:4] = np.stack((zero_left, zero_point, zero_right), axis=1) & (
            np.abs(h[:, 1:4]) <= COLLAPSE * scale[:, None]
        )
        sign = np.where(root, 0.0, np.sign(h))
    # A float beside the point that is an end of the cell carries its root
    # there; the side beyond is read past the band where h is zero to the
    # precision of the data, 1, 2, 4... spacings of the floats at the larger
    # end of the cell out (at 0, those of the end are denormal), up to 2**63
    # of them: that band is one root, across the cells of the grid it may
    # span. A step past an end of the row's interval is brought back to it;
    # where h is zero there too, the root is that end's.
    same = x[:, 1:] == x[:, :-1]
    root[:, 0] |= root[:, 1] & same[:, 0]
    root[:, 4] |= root[:, 3] & same[:, 3]
    outside = np.full(h.shape[:1] + (2,), np.nan)
    past = np.zeros(h.shape[:1] + (2,), dtype=bool)
    for column, end, toward in ((0, a, -1.0), (1, b, 1.0)):
        reach = np.flatnonzero(root[:, 4 * column])
        if not reach.size:
            continue
        scales = np.maximum(np.abs(a[reach]), np.abs(b[reach]))
        outside[reach, column], past[reach, column] = _sign_beyond(
            equation,
            [v[reach] for v in inputs],
            end[reach],
            toward,
            np.spacing(scales),
        )
    for k in range(4):
        with np.errstate(invalid="ignore"):
            side = (
                ~root[:, k]
                & ~root[:, k + 1]
                & (x[:, k] < x[:, k + 1])
                & (sign[:, k] * sign[:, k + 1] < 0)
            )
        brackets.append(
            (
                rows[side],
                x[side, k],
                x[side, k + 1],
                h[side, k],
                h[side, k + 1],
                scale[side],
            )
        )
    # Each run of roots, from ``first`` to ``last``, between floats that are
    # not.
    for first in range(5):
        for last in range(first, 5):
            run = root[:, first : last + 1].all(axis=1)
            if first:
                run &= ~root[:, first - 1]
            if last < 4:
                run &= ~root[:, last + 1]
            where = np.flatnonzero(run)
            if not where.size:
                continue
            least = first + np.argmin(np.abs(h[where, first : last + 1]), axis=1)
            value = x[where, least]
            before = sign[where, first - 1] if first else outside[where, 0]
            after = sign[where, last + 1] if last < 4 else outside[where, 1]
            with np.errstate(invalid="ignore"):
                simple = before * after < 0
            # A simple root at an end, or whose change of sign lies beyond
            # it: the exact zero of the grid there, or the next cell. At an
            # end of the row's interval: the root of that end, and the grid.
            ends = np.zeros(where.size, dtype=bool)
            counted = np.zeros(where.size, dtype=bool)
            if not first:
                ends |= past[where, 0]
                counted |= np.sign(h[where, 0]) != before
            if last == 4:
                ends |= past[where, 1]
                counted |= np.sign(h[where, 4]) != after
            add = simple & ~counted & ~ends
            found.add(rows[where[add]], value[add], 1)
            twice = ~simple & ~ends
            found.add(rows[where[twice]], value[twice], 2, critical=True)


def _merge(
    equation: _Equation,
    args: list[Any],
    found: _Found,
    reach: tuple[np.ndarray, np.ndarray],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """One root of each run of candidates whose middles are zero to the
    precision of the data, or that lie within the reach of a double root on
    an end of their row (below ``reach[0]``, above ``reach[1]``). Its value
    is the end, else the exact zero of the grid, else the critical point,
    among them, else their middle; it is double where it holds a critical
    point or two changes of sign. A run that holds both ends of a row's
    interval (not a point), or two exact zeros where the slope is 0 too (h
    identically 0 on a stretch), is no root: the rows of such runs come
    last."""
    rows = np.concatenate(found.rows)
    if not rows.size:
        empty = np.array([], dtype=float)
        none = np.array([], dtype=np.int64)
        return none, empty, np.array([], dtype=bool), none
    values = np.concatenate(found.values)
    order = np.lexsort((values, rows))
    rows, values = rows[order], values[order]
    weight = np.concatenate(found.weight)[order]
    end = np.concatenate(found.end)[order]
    critical = np.concatenate(found.critical)[order]
    zero = np.concatenate(found.zero)[order]
    flat = np.concatenate(found.flat)[order]
    same = rows[1:] == rows[:-1]
    equal = values[1:] == values[:-1]
    merge = same & equal
    test = same & ~equal
    if test.any():
        k = np.flatnonzero(test)
        middle = 0.5 * values[k] + 0.5 * values[k + 1]
        _, close = equation.criterion(middle, [a[rows[k]] for a in args])
        merge[k] = close
    # The middle of two candidates of one double root may fail the
    # criterion by rounding alone; on an end, its band is known.
    merge |= same & (
        (values[1:] < reach[0][rows[1:]]) | (values[:-1] > reach[1][rows[:-1]])
    )
    starts = np.flatnonzero(np.concatenate(([True], ~merge)))
    with np.errstate(invalid="ignore"):
        at_end = np.fmax.reduceat(np.where(end, values, np.nan), starts)
        at_zero = np.fmin.reduceat(np.where(zero, values, np.nan), starts)
        at_critical = np.fmin.reduceat(np.where(critical, values, np.nan), starts)
    middle = 0.5 * np.minimum.reduceat(values, starts) + 0.5 * np.maximum.reduceat(
        values, starts
    )
    value = np.where(
        ~np.isnan(at_end),
        at_end,
        np.where(
            ~np.isnan(at_zero),
            at_zero,
            np.where(~np.isnan(at_critical), at_critical, middle),
        ),
    )
    double = np.logical_or.reduceat(critical, starts) | (
        np.add.reduceat(weight, starts) >= 2
    )
    bottom, top = args[-2][rows], args[-1][rows]
    interval = bottom < top
    low_end = np.logical_or.reduceat(end & (values == bottom) & interval, starts)
    high_end = np.logical_or.reduceat(end & (values == top) & interval, starts)
    stretch = (low_end & high_end) | (
        np.add.reduceat(flat.astype(np.int64), starts) >= 2
    )
    first = rows[starts]
    return first[~stretch], value[~stretch], double[~stretch], first[stretch]


def solve(
    members: Members,
    inputs: list[Any],
    low: float,
    high: float,
    *,
    slope: Callable[..., Any] | None = None,
    size: Callable[..., Any] | None = None,
    within: tuple[Any, Any] | None = None,
    junctions: Iterable[float] = (),
    crossings: bool = False,
) -> Roots:
    """Every root of left(y, *inputs) = right(y, *inputs) in [low, high].

    Parameters
    ----------
    members : callable
        ``members(y, *inputs)`` gives the two members, broadcast like y
        and the inputs (rows of inputs against columns of samples).
    inputs : list of array_like
        The values of the inputs, broadcast together.
    low, high : float
        The interval searched, one end possibly infinite.
    slope : callable, optional
        ``slope(y, *inputs)``, the derivative of left - right in y: with
        it, the critical points are sought, and the double roots and the
        pairs of roots in one cell of the grid are found.
    size : callable, optional
        ``size(y, *inputs)``, the size of the terms of the residual that
        the criterion of a zero scales: |left| + |right| by default.
    within : tuple of array_like, optional
        Bounds of each set of inputs, broadcast with them, that narrow
        [low, high] for it; taken exactly (a relative bound of the output).
    junctions : iterable of float, optional
        Values of y where pieces of the members meet, added to the grid.
    crossings : bool
        Whether to say how the residual crosses zero at each root.

    Returns
    -------
    Roots
        Every root of each set of inputs, the root where there is one, and
        what the search found.
    """
    arrays = [np.asarray(v, dtype=float) for v in inputs]
    ends = [np.asarray(v, dtype=float) for v in within] if within is not None else []
    shapes = [a.shape for a in (*arrays, *ends)]
    shape = np.broadcast_shapes(*shapes) if shapes else ()
    count = math.prod(shape)
    flat = [np.broadcast_to(a, shape).reshape(-1) for a in arrays]
    bottom = np.full(count, float(low))
    top = np.full(count, float(high))
    if within is not None:
        bottom = np.maximum(bottom, np.broadcast_to(ends[0], shape).reshape(-1))
        top = np.minimum(top, np.broadcast_to(ends[1], shape).reshape(-1))
    samples = grid(low, high, junctions)
    equation = _Equation(members, slope, size)
    status = np.full(count, NONE, dtype=np.int64)
    found_rows: list[Any] = []
    found_values: list[Any] = []
    found_double: list[Any] = []
    if samples.size:
        step = max(1, MAX_ELEMENTS // samples.size)
        for start in range(0, count, step):
            rows = np.arange(start, min(start + step, count))
            args = [a[rows] for a in flat] + [bottom[rows], top[rows]]
            r, values, double, undetermined, continuum = _block(equation, samples, args)
            found_rows.append(rows[r])
            found_values.append(values)
            found_double.append(double)
            status[rows[continuum]] = CONTINUUM
            status[rows[undetermined]] = UNDETERMINED
    rows = np.concatenate(found_rows) if found_rows else np.array([], dtype=np.int64)
    values = np.concatenate(found_values) if found_values else np.array([])
    doubles = np.concatenate(found_double) if found_double else np.array([], dtype=bool)
    number = np.bincount(rows, minlength=count)
    rank = np.arange(rows.size) - np.searchsorted(rows, rows)
    width = int(number.max()) if count else 0
    every = np.full((count, width), np.nan)
    double = np.zeros((count, width), dtype=bool)
    every[rows, rank] = values
    double[rows, rank] = doubles
    settled = (status != UNDETERMINED) & (status != CONTINUUM)
    status[settled] = np.where(
        number[settled] == 0, NONE, np.where(number[settled] == 1, ONE, SEVERAL)
    )
    value = np.where(status == ONE, every[:, 0] if width else np.nan, np.nan)
    crossing = None
    if crossings:
        crossing = _crossings(equation, [*flat, bottom, top], every, double)
        crossing = crossing.reshape((*shape, width))
    return Roots(
        value.reshape(shape),
        status.reshape(shape),
        every.reshape((*shape, width)),
        double.reshape((*shape, width)),
        crossing,
    )
