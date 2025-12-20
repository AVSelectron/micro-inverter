"""
Numerical solver for the inverse-inductance cubic used in root_invL.m.

The original MATLAB function expresses the cubic in the inverse of the total
filter inductance (denoted here as ``inv_L``) as

    F(inv_L) = inv_L**3
               + (omega_sw * TDD_target) / (50 * R_base) * inv_L**2
               - r * (1 - r) * TDD_target * omega_sw**3 / (50 * R_base**3)

Setting F(inv_L) = 0 and solving for inv_L yields the physically meaningful
inverse inductance. This script re-implements the polynomial and adds a Newton
solver that returns both inv_L and the corresponding inductance values.
"""

from __future__ import annotations

import argparse
import math
from dataclasses import dataclass
from typing import Tuple


@dataclass(frozen=True)
class FilterDesignParams:
    """Container for the parameters used in the cubic equation."""

    r_base: float  # Base impedance, ohms
    omega_sw: float  # Switching angular frequency, rad/s
    tdd_target_percent: float  # Target TDD for grid-side current, %
    inductance_ratio: float  # r = Lf / (Lf + Lg), 0 < r < 1

    def __post_init__(self) -> None:
        if self.r_base <= 0:
            raise ValueError("Base impedance (r_base) must be positive.")
        if self.omega_sw <= 0:
            raise ValueError("Switching angular frequency (omega_sw) must be positive.")
        if not (0.0 < self.inductance_ratio < 1.0):
            raise ValueError("Inductance ratio (r) must lie strictly between 0 and 1.")
        if self.tdd_target_percent <= 0:
            raise ValueError("Target TDD must be positive.")


def _polynomial_coefficients(params: FilterDesignParams) -> Tuple[float, float]:
    """
    Return the compact coefficients B and C used in the cubic:

        inv_L**3 + B*inv_L**2 - C = 0
    """

    r = params.inductance_ratio
    omega = params.omega_sw
    tdd = params.tdd_target_percent
    r_base = params.r_base

    # These coefficients follow directly from root_invL.m
    b_coeff = omega * tdd / (50.0 * r_base)
    c_coeff = r * (1.0 - r) * tdd * omega**3 / (50.0 * r_base**3)
    return b_coeff, c_coeff


def root_invL(inv_L: float, params: FilterDesignParams) -> float:
    """Evaluate the cubic polynomial for a given inverse inductance."""

    b_coeff, c_coeff = _polynomial_coefficients(params)
    return inv_L**3 + b_coeff * inv_L**2 - c_coeff


def _newton_solve_invL(
    params: FilterDesignParams,
    *,
    tol: float = 1e-12,
    max_iter: int = 50,
) -> float:
    """
    Solve the cubic for inv_L using Newton-Raphson.

    The initial guess uses the dominant balance approximation:
        inv_L approx sqrt(C / B)
    """

    b_coeff, c_coeff = _polynomial_coefficients(params)

    if b_coeff <= 0 or c_coeff <= 0:
        raise ValueError("Cubic coefficients must be positive for the Newton solver.")

    inv_L = math.sqrt(c_coeff / b_coeff)

    for _ in range(max_iter):
        value = root_invL(inv_L, params)
        derivative = 3.0 * inv_L**2 + 2.0 * b_coeff * inv_L

        if derivative == 0:
            raise RuntimeError("Zero derivative encountered during Newton iteration.")

        next_inv_L = inv_L - value / derivative

        if abs(next_inv_L - inv_L) <= tol * max(1.0, abs(next_inv_L)):
            return next_inv_L

        inv_L = next_inv_L

    raise RuntimeError("Newton iteration did not converge within the allotted steps.")


def solve_filter_elements(
    params: FilterDesignParams,
    *,
    tol: float = 1e-12,
    max_iter: int = 50,
) -> Tuple[float, float, float, float]:
    """
    Compute the inverse total inductance and the individual Lf, Lg, and Cf values.

    Returns:
        inv_L_total : float
            Inverse of the total inductance (1 / L), in H^-1.
        L_total : float
            Total filter inductance L, in henries.
        L_f : float
            Inverter-side inductor value, in henries.
        L_g : float
            Grid-side inductor value, in henries.
        C_f : float
            Filter capacitance derived from Z_LCL = L / C_f = R_base, in farads.
    """

    inv_L_total = _newton_solve_invL(params, tol=tol, max_iter=max_iter)
    if inv_L_total <= 0:
        raise RuntimeError("Computed inverse inductance is non-positive.")

    L_total = 1.0 / inv_L_total
    r = params.inductance_ratio
    L_f = r * L_total
    L_g = (1.0 - r) * L_total
    C_f = L_total / (params.r_base**2)
    return inv_L_total, L_total, L_f, L_g, C_f


def _parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Solve the inverse inductance cubic from root_invL.m.",
    )
    parser.add_argument(
        "--r-base",
        type=float,
        required=True,
        help="Base impedance (ohms).",
    )
    frequency_group = parser.add_mutually_exclusive_group(required=True)
    frequency_group.add_argument(
        "--omega-sw",
        type=float,
        help="Switching angular frequency (rad/s).",
    )
    frequency_group.add_argument(
        "--f-sw",
        type=float,
        help="Switching frequency (Hz). Converted internally to rad/s.",
    )
    parser.add_argument(
        "--tdd-target",
        type=float,
        required=True,
        help="Target TDD for the grid-side current, expressed in percent.",
    )
    parser.add_argument(
        "--ratio",
        type=float,
        default=0.75,
        help="Inductance ratio r = Lf / (Lf + Lg). Default: 0.75",
    )
    parser.add_argument(
        "--tol",
        type=float,
        default=1e-12,
        help="Relative tolerance for Newton iteration. Default: 1e-12",
    )
    parser.add_argument(
        "--max-iter",
        type=int,
        default=50,
        help="Maximum Newton iterations. Default: 50",
    )
    return parser.parse_args()


def main() -> None:
    args = _parse_arguments()

    omega_sw = args.omega_sw
    if omega_sw is None:
        omega_sw = 2.0 * math.pi * args.f_sw

    params = FilterDesignParams(
        r_base=args.r_base,
        omega_sw=omega_sw,
        tdd_target_percent=args.tdd_target,
        inductance_ratio=args.ratio,
    )

    inv_L, L_total, L_f, L_g, C_f = solve_filter_elements(
        params,
        tol=args.tol,
        max_iter=args.max_iter,
    )

    print("Inverse total inductance (1/L): {:.6f} H^-1".format(inv_L))
    print("Total inductance (L): {:.9f} H".format(L_total))
    print("Inverter-side inductance (Lf): {:.9f} H".format(L_f))
    print("Grid-side inductance (Lg): {:.9f} H".format(L_g))
    print("Filter capacitance (Cf): {:.9e} F".format(C_f))


if __name__ == "__main__":
    main()
