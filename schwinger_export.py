"""Certified arithmetic from real-time selected-word enclosures to Euclidean moments.

CLI: python3 -B schwinger_export.py schwinger_cells.json > moments.json
All results are conditional on external bounds; see EXPORT.md.
"""
import argparse
import hashlib
import json
from fractions import Fraction as F
from functools import lru_cache


def require(ok, why):
    if not ok:
        raise ValueError(why)


def rational(x):
    require(type(x) in (str, int), "use integers or exact rational strings")
    try:
        return F(x)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError("invalid rational number") from exc


def interval(v):
    require(type(v) is list and len(v) == 2, "need [lower,upper]")
    a, b = map(rational, v)
    require(a <= b, "reversed bounds")
    return a, b


def intersection(v, w):
    a, b = max(v[0], w[0]), min(v[1], w[1])
    require(a <= b, "incompatible bounds")
    return a, b


def strings(pair):
    return [str(x) for x in pair]


def mul(v, w):
    terms = [a*b for a in v for b in w]
    return min(terms), max(terms)


def atan_small(x):
    # Two adjacent alternating partial sums. Inputs lie in [0,1/2].
    require(0 <= x <= F(1, 2), "atan expansion outside domain")
    term, total = x, F(0)
    for k in range(28):
        total += term/(2*k+1)
        term *= -x*x
    return total, total + term/57


# atan(1) = atan(1/2) + atan(1/3)
QUARTER = tuple(a+b for a, b in zip(atan_small(F(1, 2)), atan_small(F(1, 3))))
GRID = 2**56


@lru_cache(maxsize=8192)
def cdf(x):
    """Outward dyadic enclosure of 2 atan(x)/pi for x rational >= 0."""
    x = rational(x) if not isinstance(x, F) else x
    require(x >= 0, "negative time")
    if x > 1:
        a, b = cdf(1/x)
        return 1-b, 1-a
    # atan(x) = pi/4 - atan((1-x)/(1+x)) for x in (1/2,1].
    reflected = x > F(1, 2)
    l, u = atan_small((1-x)/(1+x) if reflected else x)
    a = F((l*GRID)//(2*QUARTER[1]), GRID)
    b = F(-((-u*GRID)//(2*QUARTER[0])), GRID)
    return (F(1, 2)-b, F(1, 2)-a) if reflected else (a, b)


def moment(cells, tail, norm, s):
    # Real part of the diagonal characteristic function is even.
    low = high = F(0)
    previous = F(0), F(0)
    for stop, values in cells:
        end = cdf(stop/s)
        mass = max(F(0), end[0]-previous[1]), end[1]-previous[0]
        a, b = mul(mass, values)
        low += a
        high += b
        previous = end
    rem = 1-previous[1], 1-previous[0]
    a, b = mul(rem, tail)
    return intersection((low+a, high+b), (F(0), norm[1])), rem[1]


def validate_context(ctx):
    require(set(ctx) == {'group','hierarchy','character','tau','enumeration','source'}
            and all(type(x) is str and x.strip() for x in ctx.values()), "invalid context")
    require(ctx['character'].strip().casefold() not in {'none','mixture','mixed'},
            "a single selected character is required")


def export(data):
    ctx = data['context']
    validate_context(ctx)
    step, cut = rational(ctx['tau']), rational(data['cut'])
    require(step > 0 and 0 < cut < 1, "invalid lag or cutoff")
    depth = data['last_lag']
    require(type(depth) is int and depth >= 3, "last_lag must be at least 3")
    kind = data['kind']
    require(kind in ('synthetic','externally-enclosed'), "uncertified readings unsupported")
    require(data['observable'] == 'real-diagonal-translation' and
            data['coverage'] == 'whole-cell', "require real diagonal whole-cell enclosures")
    prefix = data['prefix']
    require(type(prefix) is list and prefix, "need a nonempty prefix")
    result = []
    for i, w in enumerate(prefix, 1):
        require(type(w['i']) is int and i == w['i'] and w['context'] == ctx, "word scope mismatch")
        require(all(type(w[k]) is str and w[k].strip() for k in ('word','evidence')),
                "require word identity and enclosure evidence")
        norm = interval(w['norm_squared'])
        require(norm[0] >= 0, "negative norm squared")
        amplitude = (-norm[1], norm[1])
        cells = []
        start = F(0)
        for a, b, l, h in w['cells']:
            a, b = rational(a), rational(b)
            require(a == start and a < b, "partition must cover [0,R] without gaps or overlap")
            values = intersection(interval([l,h]), amplitude)
            if cells:
                intersection(cells[-1][1], values)  # closed cells must agree at the boundary
            else:
                norm = intersection(norm, values)   # D(0) = norm squared
                amplitude = (-norm[1], norm[1])
                values = intersection(values, amplitude)
            cells.append((b, values))
            start = b
        require(cells, "missing time partition")
        tail = intersection(interval(w['tail']), amplitude) if 'tail' in w else amplitude
        intersection(tail, cells[-1][1])
        moments, remainder = [norm], []
        for n in range(1, depth+1):
            val, rem = moment(cells, tail, norm, n*step)
            moments.append(intersection(val, (F(0), moments[-1][1])))
            remainder.append(str(rem))
        # C(n) is nonnegative and nonincreasing. Never fit a decay rate.
        for n in reversed(range(depth)):
            moments[n] = intersection(moments[n], (moments[n+1][0], norm[1]))
        result.append(dict(i=i, word=w['word'], kind=kind, context=ctx, C=list(map(strings,moments)),
                           evidence=w['evidence'], R=str(start), tail_values=strings(tail),
                           tail_mass_upper_lags_1_onward=remainder))
    digest = digest_of(data)
    return dict(context=ctx, cut=str(cut), prefix=result, input_sha256=digest,
                status="Conditional on supplied real-time enclosures. Neither identity nor evidence independently verified.")


def reflected(data, plan=False):
    """Scalar OS words with explicitly supplied reflected adjoint labels."""
    ctx = data['context']
    validate_context(ctx)
    tau = rational(ctx['tau'])
    depth = data['last_lag']
    require(type(depth) is int and depth>=3 and tau>0, 'invalid lag grid')
    require(0<rational(data['cut'])<1 and data['kind'] in ('synthetic','externally-enclosed'),
            'invalid cutoff or evidence type')
    require(data['prefix'] and data['observable']=='reflected-scalar-word','need OS words')
    result = []
    for i,w in enumerate(data['prefix'],1):
        require(w['context']==ctx and type(w['i']) is int and w['i']==i,'scope mismatch')
        require(w['insertions'] and isinstance(w['word'],str) and w['word'].strip(),'missing word')
        left, right = [], []
        previous = F(0)
        for label,adjoint,time,space in w['insertions']:
            t = rational(time)
            require(t>previous and all(type(k) is str and k.strip() for k in (label,adjoint)),
                    'use ordered positive times and explicit scalar labels')
            previous = t
            require(type(space) is list and len(space)==3,'three spatial coordinates required')
            xyz = [str(rational(x)) for x in space]
            left.insert(0,[adjoint,str(-t),xyz])
            right.append((label,t,xyz))
        queries = [left+[[k,str(t+n*tau),x] for k,t,x in right] for n in range(depth+1)]
        if plan:
            result.append(dict(i=i,word=w['word'],queries=queries))
            continue
        require(w['queries']==queries and len(w['values'])==depth+1,'query mismatch')
        require(isinstance(w['evidence'],str) and w['evidence'].strip(),'missing evidence')
        C = list(map(interval,w['values']))
        high = C[0][1]
        for n,(l,u) in enumerate(C):
            high = min(high,u)
            C[n] = intersection((l,u),(F(0),high))
        result.append(dict(i=i,word=w['word'],context=ctx,kind=data['kind'],
                           C=list(map(strings,C)),evidence=w['evidence']))
    return dict(context=ctx,prefix=result,cut=str(data['cut']),input_sha256=digest_of(data),
                status='Conditional on scalar OS reconstruction, reflected labels and external evaluations.')


def digest_of(data):
    return hashlib.sha256(json.dumps(data,sort_keys=True,separators=(',',':'),
                                     allow_nan=False).encode()).hexdigest()


def native(report):
    """Map moment intervals to all bins at the maximum available degree."""
    from math import comb
    n = len(report['prefix'][0]['C']) - 2
    rows = []
    for w in report['prefix']:
        C = list(map(interval, w['C']))
        lo, hi = C[0]
        scale = (1/(2**w['i']*(1+hi)), 1/(2**w['i']*(1+lo)))
        row = []
        for j in range(n+1):
            # One extra difference supplies the vacuum filter.
            a = b = F(0)
            for k in range(n-j+2):
                v = (-1)**k*comb(n,j)*comb(n-j+1,k)
                l, u = mul(C[j+k], (v,v))
                a += l
                b += u
            cap = F(1,2**w['i'])
            row.append(strings(intersection(mul((a,b),scale),(F(0),cap))))
        rows.append(row)
    return dict(context=report['context'], cut=report['cut'], kind=report['prefix'][0]['kind'],
                input_sha256=report['input_sha256'], levels=[dict(degree=n,rows=rows)],
                evidence=[(w['word'],w['evidence']) for w in report['prefix']])


def add_arguments(parser):
    parser.add_argument('--plan', action='store_true',help='generate reflected scalar queries')
    parser.add_argument('--bins', action='store_true', help='emit weighted Bernstein rows')
    parser.add_argument('input')


def _read_report(args):
    with open(args.input, encoding='utf-8') as stream:
        data = json.load(stream)
    if args.plan:
        require(not args.bins,'a query plan has no values')
        return reflected(data,True)
    report = reflected(data) if data['observable']=='reflected-scalar-word' else export(data)
    return native(report) if args.bins else report


def run_from_args(args):
    try:
        return _read_report(args)
    except (KeyError, IndexError, TypeError, AttributeError) as exc:
        raise ValueError("invalid Schwinger input structure") from exc


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    print(json.dumps(run_from_args(parser.parse_args()), indent=2))
