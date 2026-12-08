"""Fixed-physical cover obstruction and controls; no sampled Wilson certificate."""
from fractions import Fraction as F
import json
import math


def hard_gaussian(N):
    """Mass-1 relativistic Gaussian, torus side 2, spatial mesh 1/N.

    Variance/4x adjacent-plane delta is a numerical display of an analytic
    lower bound. The displayed rational lower bound uses harmonic grouping
    and remains valid without numerical trigonometry.
    """
    if type(N) is not int or N<=0:
        raise ValueError("N must be positive integer")
    L=2*N
    s=[math.sin(math.pi*j/L) for j in range(L)]
    omega=[math.sqrt(1+4*N*N*v*v) for v in s]
    variance=sum(1/(2*w) for w in omega)/L
    difference=sum(2*v*v/w for v,w in zip(s,omega))/L
    h_lower=1+F(N.bit_length()-1,2)
    cert=h_lower/64
    assert variance/(4*difference)>cert
    return {"N":N,"spacing":str(F(1,N)),
            "conditional_K_lower_rigorous":str(cert),
            "conditional_K_lower_from_plane_sums_display":variance/(4*difference),
            "real_gap":1,
            "same_eight_color_hard_tile_cover":True}


def overlapping_gaussian(mass=F(1)):
    if mass<=0:
        raise ValueError("this positive-mass calibration needs mass>0")
    # Product of piecewise-linear pair partitions, overlap quarter unit on
    # each side, gives squared vector Lipschitz constant at most 24.
    K=2+F(72)/mass**2
    return {"cover":"eight parity colors, same unit cubes with quarter-unit overlap",
            "K_upper":str(K),"dynamic_r_upper":"exp(-2*mass*physical_lag)",
            "mass":str(mass),"bound_independent_of_mesh_volume":True,
            "scope":"massive Gaussian free relativistic field only"}


def same_cover_wilson(N=4,M=1):
    if any(type(x) is not int or x<2 for x in (N,)) or type(M) is not int or M<1:
        raise ValueError("require N>=2,M>=1")
    vertices=(2*M*N)**3
    links=faces=3*vertices
    active=3*(M*N)**3
    # Symbolic β>0. No numerical line of constant physics is implied.
    return {"N":N,"physical_spatial_period":2*M,"physical_lag":1,"eight_colors":True,
            "active_links_one_hard_color":active,"all_spatial_links":links,
            "dynamic_r_squared_upper":f"(1-exp(-{4*active}*beta))^2",
            "static_K_upper":f"exp({4*links+2*faces}*beta)",
            "quarter_unit_padded_same_static_upper":True,
            "quarter_unit_padded_active_links_when_N_divisible_by_4":
                3*(M*(3*N//2))**3 if N%4==0 else None,
            "uniform_in_N_M_proved":False}


def winding_falsifier(N=8,M=2):
    # W in the x direction y=z=0 (y,z tile colors 0,0). It hits
    # exactly two colors; the parallel line y=-a,z=0 avoids both.
    if N<2 or M<1:
        raise ValueError("require N>=2,M>=1")
    hits=lambda y,z:{((x//N)%2,(y//N)%2,(z//N)%2) for x in range(2*M*N)}
    h=hits(0,0)
    hp=hits(2*M*N-1,0)
    assert len(h)==len(hp)==2 and h.isdisjoint(hp)
    return {"active_colors_hit_by_one_winding_line":len(h),
            "one_cell_shift_avoids_those_colors":True,
            "spatial_winding_length_sites":2*M*N,
            "falsifier_if_adjacent_trace_difference_squared_tends_to_zero":
              "K >= 1/[8 E_pi (f-f_shift)^2]",
            "actual_Wilson_alignment_proved":False}


if __name__=="__main__":
    print(json.dumps({"massive_Gaussian_hard":[hard_gaussian(2**k) for k in (2,4,6,8,10,14)],
      "massive_Gaussian_overlap":overlapping_gaussian(),
      "exact_finite_Wilson":[same_cover_wilson(N) for N in (4,16,64)],
      "formal_Wilson_winding_falsifier":winding_falsifier()},indent=2))
