#!/usr/bin/env python
"""Generate a live CAMPAIGN_STATUS.md: what is running, queued, done, unusable.

Reads machine state, never a cached doc. ns/frame is taken from each
replicate's own config.yaml (wfreq) with the campaign dt of 0.01 ps -- never
hardcoded per set. Process identity is resolved from /proc/<pid>/cwd, never
from `pgrep -f`, which matches the invoking shell's own command line.
"""
import os, re, glob, struct, datetime

BASE = os.path.expanduser("~/CALVADOS/examples/PARP14_MDP")
DT_PS = 0.01                      # campaign integration timestep
OUT = f"{BASE}/docs/CAMPAIGN_STATUS.md"


def cfg_get(path, key, cast=float):
    try:
        for line in open(path):
            if line.startswith(key + ":"):
                return cast(line.split(":", 1)[1].strip())
    except OSError:
        pass
    return None


def natoms_of(dcd):
    """Atom count straight from the DCD header (after the 84-byte block and title)."""
    try:
        with open(dcd, "rb") as fh:
            fh.seek(92)
            ntitle_block = struct.unpack("<i", fh.read(4))[0]
            # skip the title record AND the 4-byte Fortran marker that
            # precedes natoms -- reading at the marker yields 4, not the
            # atom count, which silently inflates every ns by ~170x.
            fh.seek(92 + 4 + ntitle_block + 4 + 4)
            return struct.unpack("<i", fh.read(4))[0]
    except Exception:
        return None


def frames_of(dcd, natoms, has_cell=True):
    hdr = 92 + 4 + 4
    try:
        with open(dcd, "rb") as fh:
            fh.seek(92)
            ntitle_block = struct.unpack("<i", fh.read(4))[0]
        hdr = 92 + 4 + ntitle_block + 4 + 4 + 4 + 4
        fs = 3 * (natoms * 4 + 8) + (56 if has_cell else 0)
        return max(0, (os.path.getsize(dcd) - hdr)) / fs, fs
    except Exception:
        return 0.0, 0



def boxes_of(setname):
    """Count harmonic restraint boxes. domains.yaml is a nested list:
    `- - 6` / `  - 88` is one box, so boxes = lines starting with '- - '."""
    f = f"{BASE}/{setname}/input/domains.yaml"
    if not os.path.isfile(f):
        return None
    return sum(1 for l in open(f) if l.startswith("- - "))


def weld_of(setname):
    """(n pairs, k) of the Go weld, or None."""
    f = f"{BASE}/{setname}/input/custom_restraints_go.txt"
    if not os.path.isfile(f):
        return None
    ls = [l for l in open(f) if l.strip() and not l.startswith("#")]
    ks = sorted({l.split()[-1] for l in ls})
    return len(ls), ",".join(ks)


def box_of(cfgpath):
    """`box:` is a YAML sequence, so its inline value is empty -- read the
    first `- <n>` item that follows it."""
    hit = False
    for line in open(cfgpath):
        if line.startswith("box:"):
            hit = True
            continue
        if hit:
            if line.startswith("- "):
                return line[2:].strip()
            return "?"
    return "?"


def comp_get(setname, key):
    for r in sorted(glob.glob(f"{BASE}/{setname}/seed-*_sample-*/")):
        f = f"{r}components.yaml"
        if os.path.isfile(f):
            for line in open(f):
                if line.strip().startswith(key + ":"):
                    return line.split(":", 1)[1].strip()
    return None



# ---- figures: required sets, from REBOOT_RESTART_PLAN.md --------------------
# A figure is buildable when every required set is at target. Parents of the
# Tier 1 khr sets are already complete, so only the khr arms gate Figures 1-2.
FIGURES = [
    ("Model A ladder + KH mechanism (F1, F2, T1-T3)",
     ["md1_md2", "mka_full", "core_full_go", "kh1_art_full", "fl_wwe_full_go"],
     "figures_modelA/ — already built"),
    ("FL setup comparison (fl_full_go vs fl_full_go_khr)",
     ["fl_full_go", "fl_full_go_khr"],
     "FL_COMPARISON_PLAN.md — the clean KH-restraint test"),
    ("FIGURE 1 — decisive KH-restraint test (H1)",
     ["mka_full_khr", "core_full_go_khr", "kh1_art_full_khr"],
     "paired 2x3 against the complete parents"),
    ("FIGURE 2 — face specificity under Model B (H2)",
     ["mka_full_khr", "core_full_go_khr", "kh1_art_full_khr"],
     "analysis only (q7_faces.py) once Figure 1 data exists"),
    ("FIGURE 3 — architecture ladder under Model B (H3, H4)",
     ["fl_full_go_khr", "md3_wwe_full_khr", "md2_wwe_full_khr",
      "md3_art_full_khr", "md2_art_full_khr", "mka_wwe_full_khr",
      "core_wwe_full_go_khr", "kh1_wwe_full_khr", "fl_wwe_full_go_khr"],
     "panel completeness, not a new test — the part to defer"),
    ("FIGURE S1 — clustered representative states",
     ["mka_full_khr", "core_full_go_khr", "kh1_art_full_khr"],
     "analysis only, ~4-8 h"),
]


# ---- live processes, identified via /proc ----------------------------------
running = {}
for pid in [p for p in os.listdir("/proc") if p.isdigit()]:
    try:
        cwd = os.readlink(f"/proc/{pid}/cwd")
        cmd = open(f"/proc/{pid}/cmdline", "rb").read().decode(errors="replace")
    except OSError:
        continue
    if not cwd.startswith(BASE) or "run.py" not in cmd:
        continue
    rel = cwd[len(BASE) + 1:]
    if "/" in rel:
        running[rel] = pid

# ---- walk every prepared set ------------------------------------------------
rows = []
for sdir in sorted(glob.glob(f"{BASE}/*/")):
    s = os.path.basename(sdir.rstrip("/"))
    reps = sorted(glob.glob(f"{sdir}seed-*_sample-*/"))
    if not reps:
        continue
    done_ns, live, tgt_ns, nrep = [], 0, None, 0
    for rdir in reps:
        rel = rdir[len(BASE) + 1:].rstrip("/")
        cfg = f"{rdir}config.yaml"
        if not os.path.isfile(cfg):
            continue
        nrep += 1
        steps = cfg_get(cfg, "steps", int)
        wfreq = cfg_get(cfg, "wfreq", int)
        if steps and tgt_ns is None:
            tgt_ns = steps * DT_PS / 1000.0
        ns_per_frame = (wfreq * DT_PS / 1000.0) if wfreq else None
        dcds = glob.glob(f"{rdir}*.dcd")
        dcds = [d for d in dcds if not os.path.basename(d).startswith("backup_")]
        ns = 0.0
        if dcds and ns_per_frame:
            na = natoms_of(dcds[0])
            if na:
                nf, _ = frames_of(dcds[0], na)
                ns = nf * ns_per_frame
        done_ns.append(ns)
        if rel in running:
            live += 1
    if not nrep:
        continue
    rows.append(dict(set=s, nrep=nrep, live=live, tgt=tgt_ns or 0,
                     ns=done_ns, tot=sum(done_ns),
                     ckpt=sum(1 for r in reps if os.path.isfile(f"{r}restart.chk"))))

# ---- unusable sets, read from the committed record --------------------------
def read_unusable(path):
    """Read ONLY the fenced `unusable:` block of UNUSABLE_SETS.md.

    The prose around it has tables, strike-throughs and a reversal, so a regex
    over the whole file returns nonsense -- it previously reported `fl_full_go`
    (a set that was running at the time) and the bare token `2026` as unusable.
    """
    out, in_fence, in_key = [], False, False
    if not os.path.isfile(path):
        return out
    for line in open(path):
        t = line.rstrip()
        if t.startswith("```"):
            in_fence = not in_fence
            if not in_fence:
                in_key = False
            continue
        if not in_fence:
            continue
        if re.match(r"^\w+:", t):
            in_key = t.startswith("unusable:")
            continue
        if in_key:
            m = re.match(r"^\s*-\s*([A-Za-z0-9_]+)", t)
            if m:
                out.append(m.group(1))
    return sorted(set(out))


unusable = read_unusable(f"{BASE}/docs/UNUSABLE_SETS.md")

RUN = [r for r in rows if r["live"]]
# Unusable sets must not be counted as outstanding work. Three of them (md,
# mka, md3art) are empty directories with no trajectory at all, so they would
# otherwise show as 25 reps of pending work that nobody intends to run.
_u = set(unusable)
_rest = [r for r in rows if not r["live"] and r["tgt"] and r["set"] not in _u]
PEND = [r for r in _rest if r["tot"] < 0.98 * r["tgt"] * r["nrep"]]
DONE = [r for r in _rest if r["tot"] >= 0.98 * r["tgt"] * r["nrep"]]
EXCL = [r for r in rows if not r["live"] and r["set"] in _u]

now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
load = open("/proc/loadavg").read().split()[0]
L = []
L.append(f"# Campaign status — {now}\n")
L.append("**Generated by `sim_analysis/campaign_status.py` from live machine state.**")
L.append("Do not hand-edit: rerun it. Every ns is computed from the replicate's own")
L.append(f"DCD and its own `config.yaml` wfreq. Pollux load average: **{load}**.\n")

L.append("## Running now\n")
if RUN:
    L.append("| set | live reps | progress | target | checkpoints |")
    L.append("|---|---|---|---|---|")
    for r in sorted(RUN, key=lambda x: -x["tot"]):
        mn, mx = min(r["ns"]), max(r["ns"])
        L.append(f"| `{r['set']}` | **{r['live']}/{r['nrep']}** | "
                 f"{mn:.1f}–{mx:.1f} ns/rep | {r['tgt']:.0f} ns | {r['ckpt']}/{r['nrep']} |")
else:
    L.append("_Nothing is running._")

L.append("\n## Construct and parameters (running sets)\n")
for r in sorted(RUN, key=lambda x: x["set"]):
    st = r["set"]
    rep = sorted(glob.glob(f"{BASE}/{st}/seed-*_sample-*/"))[0]
    c = f"{rep}config.yaml"
    nb = boxes_of(st)
    w = weld_of(st)
    L.append(f"### `{st}`\n")
    L.append("| | |")
    L.append("|---|---|")
    L.append(f"| construct | full-length PARP14, 1 chain, {cfg_get(c,'steps',int) and ''}"
             f"{natoms_of(sorted(glob.glob(f'{rep}*.dcd'))[0]) if glob.glob(f'{rep}*.dcd') else '?'} beads (1 per residue) |")
    L.append(f"| replicates | {r['nrep']} (seed 1-{r['nrep']}, sample 0) |")
    L.append(f"| length | {r['tgt']:.0f} ns ({cfg_get(c,'steps',int):,} steps x 0.01 ps) |")
    L.append(f"| frames | {cfg_get(c,'wfreq',int)*DT_PS/1000:.3f} ns/frame (wfreq {cfg_get(c,'wfreq',int)}) |")
    L.append(f"| checkpoint | every {(cfg_get(c,'checkpoint_interval',int) or 0)*DT_PS/1000:.0f} ns |")
    L.append(f"| temperature | {cfg_get(c,'temp')} K |")
    L.append(f"| ionic strength | {cfg_get(c,'ionic')} M, pH {cfg_get(c,'pH')} |")
    L.append(f"| box | {box_of(c)} nm cube |")
    L.append(f"| harmonic boxes | **{nb}** (k_harmonic {comp_get(st,'k_harmonic')}, "
             f"cutoff_restr {comp_get(st,'cutoff_restr')}, use_com {comp_get(st,'use_com')}) |")
    if w:
        L.append(f"| Go weld | {w[0]} CA-CA pairs, k = {w[1]} |")
    L.append(f"| platform | {cfg_get(c,'platform',str)}, {cfg_get(c,'threads',int)} threads/rep |")
    L.append("")

L.append("\n## Not running — remaining planned work\n")
L.append("**Nothing is queued.** There is no scheduler on pollux: the only")
L.append("simulations that exist are the running ones above. The sets below are")
L.append("prepared and below target, and would each have to be launched by hand.")
L.append("Sets on the unusable list are excluded and listed separately.\n")
if PEND:
    L.append("| set | reps | furthest rep | target | remaining (replicate-ns) |")
    L.append("|---|---|---|---|---|")
    for r in sorted(PEND, key=lambda x: -(x["tgt"] * x["nrep"] - x["tot"]))[:40]:
        rem = r["tgt"] * r["nrep"] - r["tot"]
        L.append(f"| `{r['set']}` | {r['nrep']} | {max(r['ns']):.1f} ns | "
                 f"{r['tgt']:.0f} ns | {rem:,.0f} |")
    L.append(f"\n**Total outstanding: {sum(r['tgt']*r['nrep']-r['tot'] for r in PEND):,.0f} replicate-ns.**")
else:
    L.append("_Nothing pending._")

L.append("\n## Complete (at or above target)\n")
if DONE:
    L.append("| set | reps | ns/rep |")
    L.append("|---|---|---|")
    for r in sorted(DONE, key=lambda x: x["set"]):
        L.append(f"| `{r['set']}` | {r['nrep']} | {max(r['ns']):.0f} |")
else:
    L.append("_None._")

L.append("\n## Figures — what the available data supports\n")
state = {r["set"]: r for r in rows}


def set_ready(name):
    r = state.get(name)
    if not r or not r["tgt"]:
        return False, "no directory"
    if r["tot"] >= 0.98 * r["tgt"] * r["nrep"]:
        return True, f"{max(r['ns']):.0f} ns x {r['nrep']}"
    return False, f"{max(r['ns']):.0f}/{r['tgt']:.0f} ns"


L.append("| figure | status | missing |")
L.append("|---|---|---|")
for title, need, note in FIGURES:
    miss = [(n, set_ready(n)[1]) for n in need if not set_ready(n)[0]]
    if not miss:
        L.append(f"| {title} | **READY** | — |")
    else:
        rem = sum(max(0.0, state[n]["tgt"] * state[n]["nrep"] - state[n]["tot"])
                  for n, _ in miss if n in state)
        names = ", ".join(f"`{n}` ({w})" for n, w in miss[:4])
        if len(miss) > 4:
            names += f", +{len(miss)-4} more"
        L.append(f"| {title} | blocked | {names} — **{rem:,.0f} replicate-ns** |")
L.append("")
for title, need, note in FIGURES:
    L.append(f"- **{title}** — {note}")

L.append("\n## Marked unusable — not counted as outstanding\n")
L.append("From `docs/UNUSABLE_SETS.md` — excluded from figures; do not re-check.\n")
L.append(", ".join(f"`{u}`" for u in unusable) if unusable else "_none recorded_")
if EXCL:
    L.append("\nPrepared directories these still occupy (excluded above):\n")
    L.append("| set | rep dirs | trajectories | note |")
    L.append("|---|---|---|---|")
    for r in sorted(EXCL, key=lambda x: x["set"]):
        ntraj = sum(1 for n in r["ns"] if n > 0)
        note = "empty dirs, no trajectory" if ntraj == 0 else f"max {max(r['ns']):.0f} ns"
        L.append(f"| `{r['set']}` | {r['nrep']} | {ntraj} | {note} |")

os.makedirs(os.path.dirname(OUT), exist_ok=True)
open(OUT, "w").write("\n".join(L) + "\n")
print("\n".join(L[:40]))
print(f"\n--- wrote {OUT} ---")
