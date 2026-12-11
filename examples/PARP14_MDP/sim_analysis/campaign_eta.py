import collections, glob, os, struct
BASE = "/home/sbali/CALVADOS/examples/PARP14_MDP"

def natoms_of(dcd):
    with open(dcd, "rb") as fh:
        fh.seek(92)
        nt = struct.unpack("<i", fh.read(4))[0]
        # +4 skips the Fortran record marker that precedes natoms; reading at
        # the marker yields 4, not the atom count, inflating every ns ~170x.
        fh.seek(92 + 4 + nt + 4 + 4)
        return struct.unpack("<i", fh.read(4))[0]

rows = [l.split("\t") for l in open(f"{BASE}/throughput_samples.tsv").read().strip().split("\n")[1:]]
d = collections.defaultdict(list)
for e, s, r, b, ld in rows: d[(s, r)].append((int(e), int(b)))

fs, nsf = {}, {}
for s in {k[0] for k in d}:
    f = [x for x in glob.glob(f"{BASE}/{s}/seed-1_sample-0/*.dcd") if "backup" not in x][0]
    n = natoms_of(f); fs[s] = 3 * (n * 4 + 8) + 56
    cfg = open(f"{BASE}/{s}/seed-1_sample-0/config.yaml").read()
    w = [int(l.split(":")[1]) for l in cfg.split("\n") if l.startswith("wfreq:")][0]
    dt = 0.01  # campaign dt in ps; config.yaml carries no dt key (see campaign_status.py DT_PS)
    nsf[s] = w * dt / 1000.0

rate, done, span = collections.defaultdict(list), collections.defaultdict(list), {}
for (s, r), v in d.items():
    v.sort(); de = v[-1][0] - v[0][0]; db = v[-1][1] - v[0][1]
    if de > 0: rate[s].append(db / fs[s] * nsf[s] / (de / 86400.0))
    done[s].append(v[-1][1] / fs[s] * nsf[s]); span[s] = de / 3600.0

tot_rate = 0; tot_rem = 0
print("%-18s %5s %7s %9s %8s %7s" % ("set", "beads", "ns/rep", "ns/day/rep", "remain", "ETA d"))
for s in sorted(rate):
    m = sum(rate[s]) / len(rate[s]); rem = sum(1000 - x for x in done[s])
    tot_rate += m * len(rate[s]); tot_rem += rem
    print("%-18s %5d %4.0f-%3.0f %9.0f %8.0f %7.2f" % (
        s, (fs[s] - 56) // 12 - 2, min(done[s]), max(done[s]), m, rem, rem / (m * len(rate[s]))))
print("\nwindow %.1f h | campaign %.0f replicate-ns/day | remaining %.0f | ETA all %.2f d"
      % (max(span.values()), tot_rate, tot_rem, tot_rem / tot_rate))
