"""Run with Python 3.10+. Add --enumerate to check each pair (choice,Z) in C++."""
from pathlib import Path
import argparse
import subprocess
import sys
import time

import classify as c

N = 3600
M = 225
T = c.index(N) // 6
D = c.divisors(N)
S = c.divisors(M)
PAIRS = [(s,2*s) for s in S] + [(16*s,8*s) for s in S]
ORDER = [d for d,e in PAIRS] + [e for d,e in PAIRS] + [4*s for s in S]


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def coefficient(weights):
    """Coefficient of X^T in product(1+X^w), using the complementary sum."""
    b = sum(weights)-T
    a = [1]+[0]*b
    for w in weights:
        for j in range(b,w-1,-1):
            a[j] += a[j-w]
    return a[b]


def inspect_choice(shape, weights):
    active = [u << j for u,l,h,mode in shape for j in range(l,h+1)]
    ends = {u << j for u,l,h,mode in shape for j in (l,h)}
    check({15,240} <= ends, "The two necessary endpoint entries must be nonzero.")
    w = dict(zip(D,weights))
    for d,e in PAIRS:
        endpoint = 15 if d % 2 else 240
        for t in active:
            diff = c.entry(N,d,t)-c.entry(N,e,t)
            check(diff == (180 if t == endpoint else 0), "Wrong row difference.")
    lower = sum(min(w[d],w[e]) for d,e in PAIRS)
    check(lower > sum(weights)-T, "The disjoint pairs did not exclude this choice.")
    return lower, [w[d] for d in ORDER]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--enumerate", action="store_true")
    args = parser.parse_args()
    check(T == 1440 and sorted(ORDER)==list(D), "Wrong denominator ordering.")
    start = time.perf_counter()
    counts, answers = c.run(N,1,M)
    print("classify.py:", counts, "seconds:", round(time.perf_counter()-start,4))
    check(counts==[N,1,2,63,12,0,0] and not answers, "Main search mismatch.")
    choices = [x for u in c.odd_supports(M,1) for x in c.shapes(N,1,u)]
    check(len(choices)==63, "Wrong number of choices.")
    # Count recursive visits to Step 3 without changing the classifier.
    code = next(x for x in c.lines.__code__.co_consts if getattr(x,"co_name",None)=="visit")
    visits = 0
    def profile(frame,event,arg):
        nonlocal visits
        if event=="call" and frame.f_code is code:
            visits += 1
    old = sys.getprofile()
    try:
        sys.setprofile(profile)
        for shape,weights in choices:
            check(not list(c.lines(N,1,shape,weights)), "Unexpected line.")
    finally:
        sys.setprofile(old)
    print("Step 3 recursive calls (including roots):", visits)
    checked = [inspect_choice(shape,w) for shape,w in choices]
    expected = [coefficient(w) for _,w in choices]
    print("Maximum omitted weight allowed:", max(sum(w)-T for _,w in choices))
    print("Minimum omitted weight required:", min(v for v,_ in checked))
    print("Counts by coefficient extraction:", sum(expected), "largest:", max(expected))
    check(sum(expected)==1941265392, "Wrong coefficient sum.")
    if not args.enumerate:
        return
    exe = "enumerate_3600.exe" if sys.platform=="win32" else "enumerate_3600"
    data = [str(len(choices))]+[" ".join(map(str,w)) for _,w in checked]
    result = subprocess.run([str(Path(__file__).resolve().with_name(exe))],
                            input="\n".join(data)+"\n", text=True, check=True,
                            capture_output=True)
    out = result.stdout.splitlines()
    check(len(out)==len(choices)+2, "Incomplete enumeration.")
    for j,exp in enumerate(expected,1):
        check(list(map(int,out[j-1].split()))==[j,exp,0], f"Mismatch at choice {j}.")
    check(out[-2]==f"total {sum(expected)} 0", "Wrong total.")
    print("C++ enumeration (tested, passed):",out[-2],out[-1])
    print("Counts agree for all 63 choices.")


if __name__=="__main__":
    main()
