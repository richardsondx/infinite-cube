#!/usr/bin/env python3
"""Rational error budget for a heat-filtered selected-phase contrast."""
import argparse
from fractions import Fraction as F
import json
from math import isqrt
from pathlib import Path


def q(x):
    if type(x) is not int and not isinstance(x,str):
        raise ValueError("use exact rational integers or strings")
    return F(x)


def interval(x):
    if not isinstance(x,list) or len(x)!=2:
        raise ValueError("expected interval [lower,upper]")
    a,b=map(q,x)
    if a>b:
        raise ValueError("interval endpoints out of order")
    return a,b


def sqrt_upper(x, scale=10**12):
    k=isqrt((x.numerator*scale*scale)//x.denominator)
    if k*k*x.denominator < x.numerator*scale*scale:
        k+=1
    return F(k,scale)


def grade(data):
    if data.get("kind")!="externally-enclosed-phase-filter":
        raise ValueError("expected externally-enclosed-phase-filter")
    n0,n1=interval(data["finite_norm_squared"])
    a0,a1=interval(data["finite_numerator"])
    err=q(data["projection_error_squared_upper"])
    M=q(data["operator_norm_upper"])
    extra=q(data.get("other_absolute_error_upper",0))
    if min(n0,err,M,extra)<0:
        raise ValueError("negative norm or error input")
    result={"status":"inconclusive","projection_norm_squared_lower":str(max(F(0),n0-err)),
            "provenance":data.get("provenance"),
            "scope":"conditional on independently certified source, target and error bounds"}
    if n0<=err:
        result["reason"]="no certified nonzero exact ground component"
        return result

    vals=[a/n for a in (a0,a1) for n in (n0,n1)]
    lo,hi=min(vals),max(vals)
    heat=2*M*sqrt_upper(err/n0)
    out=[max(-M,lo-heat),min(M,hi+heat)]
    if out[0]>out[1]:
        raise ValueError("finite numerator incompatible with the asserted norm bound")
    result.update(heat_error_upper=str(heat), weighted_ground_interval=list(map(str,out)),
                  status="weighted_ground_only")
    sel=data.get("selector")
    if not isinstance(sel,dict):
        return result
    osc=q(sel["contrast_oscillation_upper"])
    p=q(sel["subregion_phase_mass_lower"])
    a=q(sel["outside_amplitude_upper"])
    b=q(sel["inside_amplitude_lower"])
    m=sel["power"]
    if not(0<p<=1 and 0<=a<b and osc>=0 and type(m) is int and 1<=m<=256):
        raise ValueError("invalid selector region/mass/power")
    bias=osc+2*M*min(F(1),(a/b)**(2*m)/p)
    lower,upper=out[0]-bias-extra,out[1]+bias+extra
    result.update(status="certified_negative_selected_contrast" if upper<0 else
                         "certified_positive_selected_contrast" if lower>0 else "inconclusive",
                  selector_error_upper=str(bias),other_error_upper=str(extra),
                  selected_interval=[str(lower),str(upper)])
    return result


def control():
    # Exact model: 2 phases of mass 1/2, contrast -1 and +1.
    # Ground selector amplitudes 1 and (1/4)^4. A finite-time
    # orthogonal positive-energy residue contributes norm^2 10^-6
    # and +1 to the contrast on that residual direction.
    P=F(1,2); Q=P*F(1,4)**8; E=F(1,10**6)
    n=P+Q+E
    a=-P+Q+E
    d={"kind":"externally-enclosed-phase-filter","finite_norm_squared":[str(n),str(n)],
       "finite_numerator":[str(a),str(a)],"projection_error_squared_upper":str(E),
       "operator_norm_upper":1,
       "selector":{"contrast_oscillation_upper":0,"outside_amplitude_upper":"1/4",
                   "inside_amplitude_lower":1,"subregion_phase_mass_lower":"1/2","power":4},
       "provenance":"exact two-phase control, not Wilson evidence"}
    yes=grade(d)
    assert yes["status"]=="certified_negative_selected_contrast"
    assert F(yes["selected_interval"][0])<=-1<=F(yes["selected_interval"][1])
    missing=grade({**d,"selector":None})
    assert missing["status"]=="weighted_ground_only"
    bad=grade({**d,"projection_error_squared_upper":str(n)})
    assert bad["status"]=="inconclusive"
    return {"exact_control":yes,"no_selector_bound":missing,"possible_zero_ground":bad}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--control",action="store_true")
    g.add_argument("--manifest",type=Path)
    a=p.parse_args()
    try:
        print(json.dumps(control() if a.control else grade(json.loads(a.manifest.read_text())),indent=2))
    except (ValueError,KeyError,OSError,ZeroDivisionError) as e:
        p.error(str(e))
