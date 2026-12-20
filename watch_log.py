#!/usr/bin/env python3
"""Live viewer for Code_Aster STAT_NON_LINE logs (live-stage*.log).


  python3 watch_log.py build/live-stage*.log            # live window, refreshes every 2 s
  python3 watch_log.py --once out.png build/live-stage3.log   # one PNG per log: out-<log>.png
  python3 watch_log.py --tol 1e-4 build/live-stage3.log       # match RESI_GLOB_RELA
Needs: python3, matplotlib, numpy.
"""
import argparse, os, re, sys, time
import matplotlib


TAG = re.compile(r"^\[(\d+),(\d+)\]<std(?:out|err)>:\s?")
RE_INST = re.compile(r"instant de calcul\s*:\s*([0-9.eE+-]+)(?:\s*-\s*niveau de d\S*coupe\s*:\s*(\d+))?", re.I)
RE_OK = re.compile(r"Crit\S*re\(s\) de convergence atteint", re.I)
RE_CPU = re.compile(r"Temps CPU consomm\S* dans ce pas de temps\s*:\s*(.+)", re.I)
RE_NEWT = re.compile(r"Nombre d.it\S*rations de Newton\s*:\s*(\d+)", re.I)



def _num(c):
    try:
        return float(c.replace("X", "").strip())
    except ValueError:
        return None



def parse_row(line):
    """Newton table row: | it | RELATIF | other residual columns... | OPTION |"""
    if not line.lstrip().startswith("|"):
        return None
    cells = [c.strip() for c in line.strip().strip("|").split("|")]
    c0 = cells[0].replace("X", "").strip()
    if len(cells) < 2 or not c0.isdigit():
        return None
    rel = _num(cells[1])
    if rel is None:
        return None
    return int(c0), rel, (_num(cells[2]) if len(cells) > 2 else None)



def parse_duration(txt):
    s = 0.0
    for val, unit in re.findall(r"([0-9.]+)\s*([hms])\b", txt):
        s += float(val) * {"h": 3600, "m": 60, "s": 1}[unit]
    return s



class Parser:
    def __init__(self):
        self.attempts = []
        self.cur = None
        self.rank = None


    def _close(self):
        if self.cur is not None:
            self.attempts.append(self.cur)
            self.cur = None


    def feed(self, line):
        m = TAG.match(line)
        if m:
            rank, line = int(m.group(2)), line[m.end():]
            if self.rank is None:
                if not RE_INST.search(line):
                    return
                self.rank = rank
            elif rank != self.rank:
                return
        line = line.rstrip("\n")
        m = RE_INST.search(line)
        if m:
            self._close()
            self.cur = dict(inst=float(m.group(1)), level=int(m.group(2) or 1),
                            its=[], ok=False, cpu=None, newton=None)
            return
        if self.cur is None:
            return
        row = parse_row(line)
        if row:
            self.cur["its"].append(row)
            return
        if RE_OK.search(line):
            self.cur["ok"] = True
            return
        m = RE_CPU.search(line)
        if m:
            self.cur["cpu"] = parse_duration(m.group(1))
            return
        m = RE_NEWT.search(line)
        if m:
            self.cur["newton"] = int(m.group(1))


    def all_attempts(self):
        return self.attempts + ([self.cur] if self.cur else [])



class Follower:
    def __init__(self, paths):
        self.paths = paths
        self.offsets = {}
        self.parser = Parser()


    def refresh(self):
        for p in self.paths:
            if not os.path.exists(p):
                continue
            size = os.path.getsize(p)
            off = self.offsets.get(p, 0)
            if size < off:
                self.offsets = {}
                self.parser = Parser()
                return self.refresh()
            if size == off:
                continue
            with open(p, "r", errors="replace") as f:
                f.seek(off)
                data = f.read()
            end = data.rfind("\n")
            if end < 0:
                continue
            self.offsets[p] = off + len(data[:end + 1].encode("utf-8", "replace"))
            for line in data[:end + 1].splitlines():
                self.parser.feed(line)



def _plain_time_axis(ax):
    ax.ticklabel_format(axis="x", useOffset=False, style="plain")
    for lab in ax.get_xticklabels():
        lab.set_rotation(30)
        lab.set_ha("right")


fig_twins = {}



def draw(axs, fol, tol):
    import numpy as np
    from matplotlib.collections import LineCollection
    for a in fig_twins.pop(id(axs), []):
        a.remove()
    for a in axs.flat:
        a.clear()
    ax1, ax2, ax3, ax4, ax5, ax6, ax7, ax8 = axs.flat
    atts = [a for a in fol.parser.all_attempts() if a["its"]]
    done = [a for a in atts if a["ok"]]
    failed = [a for a in atts[:-1] if not a["ok"]]
    if not atts:
        ax1.text(0.5, 0.5, "waiting for data...", ha="center")
        return "no data"
    last = atts[-1]
    twins = []

    # 1. current step
    prev = done[-1] if done and done[-1] is not last else None
    if prev:
        ax1.semilogy([i[0] for i in prev["its"]], [i[1] for i in prev["its"]], "o-", color="0.7", label=f"previous step t={prev['inst']:.6g}")
    ax1.semilogy([i[0] for i in last["its"]], [i[1] for i in last["its"]], "o-", color="C0", label=f"current t={last['inst']:.6g} (level {last['level']})")
    ax1.axhline(tol, color="g", ls="--", label=f"RESI_GLOB_RELA = {tol:g}")
    ax1.set_xlabel("Newton iteration"); ax1.set_ylabel("relative residual"); ax1.set_title("Convergence, current step")
    ax1.legend(fontsize=7); ax1.grid(True, which="both", alpha=.3)

    # 2. last 300 attempts
    xs, ys, cs = [], [], []
    for a in atts[-300:]:
        c = "C0" if a["ok"] else ("C1" if a is last else "r")
        for it in a["its"]:
            xs.append(len(xs)); ys.append(it[1]); cs.append(c)
    ax2.scatter(xs, ys, c=cs, s=6); ax2.set_yscale("log")
    ax2.axhline(tol, color="g", ls="--")
    ax2.set_xlabel("iteration (last 300 attempts)"); ax2.set_ylabel("relative residual")
    ax2.set_title("Residual history, recent (red = failed)"); ax2.grid(True, which="both", alpha=.3)

    # 3. all accepted steps: one curve per step, colour = time
    stride = max(1, len(done) // 600)
    px, py, pc, segs, cols = [], [], [], [], []
    for s in done[::stride]:
        x_ = [i[0] for i in s["its"]]; y_ = [i[1] for i in s["its"]]
        px += x_; py += y_; pc += [s["inst"]] * len(x_)
        if len(x_) > 1:
            segs.append(np.column_stack([x_, y_])); cols.append(s["inst"])
    ax3.set_yscale("log")
    if px:
        sc = ax3.scatter(px, py, c=pc, s=4, cmap="viridis", alpha=.5)
        if segs:
            lc = LineCollection(segs, array=np.array(cols), cmap="viridis", linewidths=.6, alpha=.4)
            lc.set_clim(sc.get_clim()); ax3.add_collection(lc)
    for s in failed[-50:]:
        ax3.plot([i[0] for i in s["its"]], [i[1] for i in s["its"]], "-", color="r", lw=.8, alpha=.6)
    ax3.axhline(tol, color="g", ls="--")
    ax3.set_xlabel("Newton iteration"); ax3.set_ylabel("relative residual")
    ax3.set_title("Convergence, all steps (colour = time, red = failed)"); ax3.grid(True, which="both", alpha=.3)

    # 4. whole residual history vs time
    stride = max(1, len(atts) // 8000)
    hx, hy, hc = [], [], []
    for k, a in enumerate(atts):
        if k % stride and a["ok"]:
            continue
        c = "C0" if a["ok"] else ("C1" if a is last else "r")
        for it in a["its"]:
            hx.append(a["inst"]); hy.append(it[1]); hc.append(c)
    ax4.scatter(hx, hy, c=hc, s=2, alpha=.6); ax4.set_yscale("log")
    ax4.axhline(tol, color="g", ls="--")
    ax4.set_xlabel("time (instant)"); ax4.set_ylabel("relative residual")
    ax4.set_title("Whole residual history (every iteration)"); ax4.grid(True, which="both", alpha=.3)
    _plain_time_axis(ax4)

    # 5. CPU per step
    t = [a["inst"] for a in done]
    cpu = [a["cpu"] if a["cpu"] is not None else np.nan for a in done]
    ax5.plot(t, cpu, ".-", color="C0"); ax5.set_xlabel("time (instant)"); ax5.set_ylabel("CPU per step (s)", color="C0")
    ax5.grid(True, alpha=.3); ax5.set_title("Calculation time")
    if any(np.isfinite(cpu)):
        ax5b = ax5.twinx(); twins.append(ax5b)
        ax5b.plot(t, np.nancumsum(cpu) / 3600, color="C3"); ax5b.set_ylabel("cumulative (h)", color="C3")
    else:
        ax5.text(0.5, 0.5, "no 'Temps CPU' lines in log", transform=ax5.transAxes, ha="center")
    _plain_time_axis(ax5)

    # 6. Newton iterations and subdivision level
    nit = [a["newton"] if a["newton"] is not None else max(len(a["its"]) - 1, 0) for a in done]
    ax6.bar(t, nit, width=(max(t) - min(t)) / max(len(t), 1) * 0.8 if len(t) > 1 else 0.001, color="C0")
    ax6.set_xlabel("time (instant)"); ax6.set_ylabel("Newton iterations"); ax6.set_title("Iterations per step / subdivision level")
    ax6b = ax6.twinx(); twins.append(ax6b)
    ax6b.step(t, [a["level"] for a in done], color="C3", where="mid"); ax6b.set_ylabel("subdivision level", color="C3")
    ax6b.set_ylim(0, max([a["level"] for a in done] + [3]) + 1)
    _plain_time_axis(ax6)

    # 7. time step and DECOUPE events
    prev_t = None
    acc, fl, sub = [], [], []
    for a in atts:
        if prev_t is not None:
            dt = a["inst"] - prev_t
            if dt > 0:
                if a["ok"]:
                    acc.append((a["inst"], dt))
                    if a["level"] > 1:
                        sub.append((a["inst"], dt))
                elif a is not last:
                    fl.append((a["inst"], dt))
        if a["ok"]:
            prev_t = a["inst"]
    if acc:
        ax7.plot(*zip(*acc), ".", ms=3, color="C0", label=f"accepted ({len(acc)})")
    if fl:
        ax7.plot(*zip(*fl), "x", ms=6, color="r", label=f"failed attempt ({len(fl)})")
    if sub:
        ax7.plot(*zip(*sub), "^", ms=4, color="C1", label=f"accepted at level>1 ({len(sub)})")
    ax7.set_yscale("log")
    ax7.set_xlabel("time (instant)"); ax7.set_ylabel("time step dt")
    ax7.set_title("Time step and DECOUPE events"); ax7.grid(True, which="both", alpha=.3)
    if acc or fl or sub:
        ax7.legend(fontsize=7)
    _plain_time_axis(ax7)

    # 8. histogram of Newton iterations
    if nit:
        cnt = np.bincount(nit)
        ax8.bar(np.arange(len(cnt)), cnt, color="C0"); ax8.set_yscale("log")
    ax8.set_xlabel("Newton iterations per step"); ax8.set_ylabel("number of steps")
    ax8.set_title("Iteration distribution"); ax8.grid(True, which="both", alpha=.3)

    fig_twins[id(axs)] = twins

    tot = float(np.nansum(cpu)) if len(cpu) else 0.0
    if len(done) > 1:
        span = done[-1]["inst"] - done[0]["inst"]
        dt_avg = span / (len(done) - 1)
        rate = span / tot if tot > 0 else 0.0
    else:
        dt_avg = rate = 0.0
    nit_avg = float(np.mean(nit)) if nit else 0.0
    n_att = len(atts) - 1
    pct_fail = 100.0 * len(failed) / n_att if n_att > 0 else 0.0
    return (f"t={last['inst']:.6g}  level {last['level']}  steps {len(done)}  failed {len(failed)} ({pct_fail:.1f}%)"
            f"  CPU {tot/3600:.3f} h  last residual {last['its'][-1][1]:.2e}\n"
            f"dt_avg {dt_avg:.2e}  Newton/step {nit_avg:.1f}  progress {rate:.2e} time units per CPU s")



def main():
    import glob
    ap = argparse.ArgumentParser()
    ap.add_argument("logs", nargs="+", help="log files or glob patterns, one window/PNG per file")
    ap.add_argument("--tol", type=float, default=1e-4, help="RESI_GLOB_RELA drawn as the green line")
    ap.add_argument("--interval", type=float, default=2.0)
    ap.add_argument("--once", metavar="PNG", help="write PNG(s) once: name-<log>.png")
    a = ap.parse_args()
    if a.once:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    folls, figs = {}, {}


    def update():
        paths = sorted({q for pat in a.logs for q in glob.glob(pat)})
        for p in paths:
            name = os.path.splitext(os.path.basename(p))[0]
            if p not in folls:
                folls[p] = Follower([p])
                figs[p] = plt.subplots(4, 2, figsize=(13, 16))
                try:
                    figs[p][0].canvas.manager.set_window_title(name)
                except Exception:
                    pass
            fig, axs = figs[p]
            folls[p].refresh()
            fig.suptitle(name + ": " + draw(axs, folls[p], a.tol), fontsize=10)
            fig.tight_layout(rect=(0, 0, 1, .96))
            if a.once:
                base, ext = os.path.splitext(a.once)
                fig.savefig(f"{base}-{name}{ext or '.png'}", dpi=100)
            else:
                fig.canvas.draw_idle()


    update()
    if a.once:
        return
    plt.ion()
    plt.show(block=False)
    while not figs or plt.get_fignums():
        update()
        plt.pause(a.interval)



if __name__ == "__main__":
    main()
