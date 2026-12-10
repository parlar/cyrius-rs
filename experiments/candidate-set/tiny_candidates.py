"""Tiny cases for the candidate-list design (2026-12-09). Throwaway arithmetic, not caller code.

One idea, two rival rules.
Idea: each variant site gets the SET of carried-copy counts the reads do not rule out. The list is every
table diplotype that has an allowed count at every site.
Rule P ("today's caller"): the count today's caller takes, plus the runner-up when the best posterior
       is not above 0.8. Formula copied from cyrius-rs/src/depth_calling/copy_number_call.rs (2a69988).
Rule T ("tail"): every count whose two-sided tail is not below LEVEL. Formula and numbers copied from
       docs/design/2026-11-18-tiny-cases.py (the agreed fundamentals page).
All counts are made up. The table is a five-row cut-down of the real one.
Run:  python3 -P -B tiny_candidates.py
"""
from itertools import combinations_with_replacement
from scipy.stats import betabinom, poisson

# ---- rule T (agreed page) ----
EPS, RHO, MIX = 0.0004, 0.023, 0.03
LEVEL = 0.01 / 159


def tail(alt, ref, k, n):
    total = alt + ref
    p0 = (k / n) * (1 - EPS) + (1 - k / n) * EPS
    lo, hi = (1 - MIX) * p0, (1 - MIX) * p0 + MIX
    p = min(max(alt / total, lo), hi)
    p = min(max(p, 1e-9), 1 - 1e-9)
    s = (1 - RHO) / RHO
    d = betabinom(total, p * s, (1 - p) * s)
    return min(1.0, 2 * min(d.cdf(alt), d.sf(alt - 1)))


def allowed_t(alt, ref, n):
    return {k for k in range(n + 1) if tail(alt, ref, k, n) >= LEVEL}


# ---- rule P (today's caller) ----
ERROR_RATE = 0.1


def posterior(n, alt, ref):
    nsum = alt + ref
    count = min(alt, ref)
    prob = []
    for i in range(n + 1):
        if i == 0:
            exp = (ERROR_RATE / 3.0) * nsum
        elif i == n:
            exp = nsum - ERROR_RATE * nsum
        else:
            exp = nsum * i / n
        prob.append(poisson.pmf(count, exp))
    z = sum(prob)
    post = [p / z for p in prob]
    if ref < alt:
        post.reverse()
    return post


def allowed_p(alt, ref, n, min_read=2):
    post = posterior(n, alt, ref)
    order = sorted(range(n + 1), key=lambda k: -post[k])
    top, second = order[0], order[1]
    if top != 0 and alt <= min_read and ref >= min_read:
        return {0}, post, 0
    if post[top] >= 0.9:                       # call_reg1_cn: confident single value
        return {top}, post, top
    keep_var = (top > 0 and second > 0) or (top == n or second == n)
    if post[top] > 0.8:
        today = top
    elif keep_var:
        today = top if post[top] > 0.65 else min(top, second)
    else:
        today = None
    sure = post[top] > 0.8
    s = {top} if sure else {top, second}
    if today is not None:
        s.add(today)
    return s, post, today


# ---- a five-row cut-down table: which sites each star allele carries ----
SITES = ["100C>T", "1847G>A", "2851C>T", "4181G>C"]
TABLE = {
    "*1": set(),
    "*2": {"2851C>T", "4181G>C"},
    "*4": {"100C>T", "1847G>A", "4181G>C"},
    "*10": {"100C>T", "4181G>C"},
    "*65": {"100C>T", "2851C>T", "4181G>C"},
}
DIPLOTYPES = list(combinations_with_replacement(sorted(TABLE), 2))


def counts_of(dip):
    return {s: sum(1 for h in dip if s in TABLE[h]) for s in SITES}


def left(allowed):
    return [d for d in DIPLOTYPES if all(counts_of(d)[s] in allowed[s] for s in SITES)]


def show(name, truth, reads, n=2):
    print(f"== {name}   (truth: {truth})")
    for s in SITES:
        a, r = reads[s]
        sp, post, today = allowed_p(a, r, n)
        st = allowed_t(a, r, n)
        tails = ", ".join(f"{k}:{tail(a, r, k, n):.1e}" for k in range(n + 1))
        print(f"   {s:8s} {a:3d} alt / {r:3d} ref | today's count {today}, best posterior {max(post):.3f}"
              f" | P allows {sorted(sp)} | T allows {sorted(st)}  (tails {tails})")
    for rule, fn in (("P", lambda a, r: allowed_p(a, r, n)[0]), ("T", lambda a, r: allowed_t(a, r, n))):
        allowed = {s: fn(*reads[s]) for s in SITES}
        ds = left(allowed)
        names = ["/".join(d) for d in ds]
        verdict = "NONE fits" if not ds else ("one left" if len(ds) == 1 else f"{len(ds)} left")
        print(f"   rule {rule}: {verdict}: {', '.join(names) if names else '-'}"
              f"   | truth on the list: {'yes' if truth in names else 'NO'}")
        if len(ds) == 2:
            c0, c1 = counts_of(ds[0]), counts_of(ds[1])
            diff = [f"{s} ({c0[s]} or {c1[s]} copies; {reads[s][0]} alt / {reads[s][1]} ref)" for s in SITES if c0[s] != c1[s]]
            print(f"           separated by: {'; '.join(diff)}")
    print()


print(f"LEVEL = 0.01 / 159 = {LEVEL:.1e}\n")
show("C1 clear", "*2/*4",
     {"100C>T": (15, 15), "1847G>A": (14, 16), "2851C>T": (16, 14), "4181G>C": (30, 0)})
show("C2 skewed count, caller unsure (best posterior between 0.65 and 0.8)", "*2/*4",
     {"100C>T": (22, 4), "1847G>A": (14, 13), "2851C>T": (13, 15), "4181G>C": (28, 0)})
show("C3 a little more skew, caller sure", "*2/*4",
     {"100C>T": (24, 3), "1847G>A": (14, 13), "2851C>T": (13, 15), "4181G>C": (28, 0)})
show("C4 same share as C2 at about seven times the reads", "*2/*4",
     {"100C>T": (154, 28), "1847G>A": (98, 91), "2851C>T": (91, 105), "4181G>C": (196, 0)})
show("C5 a variant set that no table row has (1847G>A alone)", "not in the table",
     {"100C>T": (0, 30), "1847G>A": (15, 15), "2851C>T": (0, 30), "4181G>C": (0, 30)})
show("C6 a few stray alt reads where no copy carries the variant", "*1/*2",
     {"100C>T": (3, 27), "1847G>A": (0, 30), "2851C>T": (15, 15), "4181G>C": (14, 16)})

# ---- added 2026-12-09 after the check of the page: a case where rule P keeps the truth and rule T does not,
# ---- and the size of the sets at more than two copies (one site only, no table).
show("C7 strong loss of alt reads at high depth (17 in 100 reads, 370 reads)", "*2/*4",
     {"100C>T": (64, 306), "1847G>A": (185, 185), "2851C>T": (185, 185), "4181G>C": (370, 0)})


def site_only(label, alt, ref, n):
    sp, post, today = allowed_p(alt, ref, n)
    st = allowed_t(alt, ref, n)
    print(f"== {label}: {alt} alt / {ref} ref, {n} copies | today's count {today}, best posterior {max(post):.3f}"
          f" | P allows {sorted(sp)} | T allows {sorted(st)}")


site_only("S1 one site, three copies, 45 reads", 15, 30, 3)
site_only("S2 one site, four copies, 30 reads", 9, 21, 4)
site_only("S3 one site, four copies, 20 reads", 5, 15, 4)
