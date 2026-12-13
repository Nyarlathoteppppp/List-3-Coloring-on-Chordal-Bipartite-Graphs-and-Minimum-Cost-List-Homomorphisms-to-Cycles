"""Deterministic work counts on high fan-out and sparse-list inputs."""
import csv
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sparse_cycle import solve

def families(t):
    k = (1 << 127) - 1
    # Largest label is processed first by the bucket tie break.
    # The root has t candidate images, t children with only one.
    yield 'fan', k, [[0]]*(t+1), [[0]]*t + [list(range(t))], [list(range(t+1))]
    # One rare common neighbor cuts all long lists to O(1) in advance.
    if t<=256:
        yield 'rare', k, [list(range(t))]*t, [list(range(t))]*t, [[1]] + [list(range(t))]*(t-1)
    # All lists long. This implementation actually uses Theta(t^3)
    # bag bits for Theta(t^2) list entries and incidences.
    if t<=64:
        yield 'dense', k, [list(range(t))]*t, [list(range(t))]*t, [list(range(t))]*t
    # Growing binary label, many copies of 0. The shifted names keep the
    # repeated wrap at 0 from generating t copies of a long k-1.
    yield 'wrap', 1 << (16*t), [[0]]*t, [[0]]*t, [[1]]

def main():
    w = csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['family','t','k_bits','n','m','L','W','bits','arrows','probes','successes','pops'])
    for t in [4,8,16,32,64,128,256,512,1024,2048,4096,8192,16384]:
        for name,k,bags,left,right in families(t):
            counts={}
            a,b=solve(k,bags,left,right,counts=counts)
            assert all(c in row for c,row in zip(a+b,left+right))
            assert all((a[x]-b[y]) % k in (1,k-1) for x,row in enumerate(bags) for y in row)
            L=sum(map(len,left+right))
            W=sum(min(len(left[x]),len(right[y])) for x,row in enumerate(bags) for y in row)
            assert counts['bits']<=22*W and counts['arrows']<=40*W
            assert counts['probes']<=6*L and counts['successes']<=5*L
            assert counts['pops']<=2*(counts['arrows']+counts['bits'])
            w.writerow([name,t,k.bit_length(),len(left)+len(right),sum(map(len,bags)),L,W,
                        *(counts[x] for x in ('bits','arrows','probes','successes','pops'))])

if __name__=='__main__':
    main()
