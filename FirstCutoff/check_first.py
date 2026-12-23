"""Check final outward decimal arithmetic and a one-stage identity exactly.
Usage: python3 check_first.py. This short script does not replace Rank.cpp.
"""
from fractions import Fraction as F
from math import comb, factorial, prod
from pathlib import Path
import re
p = F('1.6916')
u = F('1.6914252')
J = F('2.6913408408')
m, k, n = 20, 8, 60
text = Path(__file__).with_name('Rank.log').read_text()
states, M, K, N = map(int, re.search(r'states (\d+) size (\d+) (\d+) (\d+)', text).groups())
assert (m, k, n) == (M, K, N) and states == comb(m+k, k)
assert prod(c+1 for c in [2,2,2,3,3,4,5,6]) == 90720
a, d = map(int, re.search(r'Numerator (\d+) denominator (\d+)', text).groups())
saving=int(re.search(r'lower saving numerator (\d+)',text).group(1))
assert saving==303151690418035
assert a == 12120721607558470 and d == 2**52
assert a+saving==12423873297976505
assert F(a, d) < J and 1 < u < p < 2
tail = sum((-p)**i / factorial(i) for i in range(10))
assert (1-tail)/p < F(4823,10000)
assert J + F(4823,10000)*(p-u) < 1+u
print("Checked price ceiling", F(a,d), "and cutoff upper", u)
# Independently check the conditional rank probability for a
# rational grid of possible old counts using all label permutations reduced
# to unordered sets: among z old and m incoming labels the earliest arrival
# in the bin must precede all old labels in height order to trigger the switch.
from itertools import combinations
for z in range(1,k+1):
    for fresh in range(1,6):
        r = z + fresh
        events = total = 0
        for old in combinations(range(r),z):
            for first in range(r):
                if first not in old:
                    events += first < old[0]
                    total += 1
        assert F(events,total)==F(1,z+1)
print("Checked overtake probability by enumeration.")
