"""Render the live pending PSF queue for visual inspection, without refitting."""

from __future__ import annotations

import hashlib
import json
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits


ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent
QUEUE = ROOT / "other/boi-v3-20261025/psf-campaign-20261027"
BLUE, ORANGE, GREY = "#2368ae", "#c57028", "#788596"


def read(path):
    return json.loads(Path(path).read_text())


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bins(x, y, error, lo, hi, number):
    selected = (x >= lo) & (x <= hi)
    xx, yy, ee = x[selected], y[selected], error[selected]
    label = np.minimum(((xx - lo) / (hi - lo) * number).astype(int), number - 1)
    w = 1 / ee**2
    total = np.bincount(label, weights=w, minlength=number)
    used = total > 0
    return dict(
        x=np.bincount(label, weights=w * xx, minlength=number)[used] / total[used],
        y=np.bincount(label, weights=w * yy, minlength=number)[used] / total[used],
        error=1 / np.sqrt(total[used]),
        count=np.bincount(label, minlength=number)[used],
    )


def limits(binned):
    lower = min(float(np.min(b["y"] - b["error"])) for b in binned if len(b["x"]))
    upper = max(float(np.max(b["y"] + b["error"])) for b in binned if len(b["x"]))
    padding = max((upper - lower) * 0.12, 1.0)
    return lower - padding, upper + padding


def axis_style(ax, xlabel, lo, hi):
    ax.set(xlabel=xlabel, ylabel="Relative flux (ppm)", xlim=(lo, hi))
    ax.axhline(0, color="#c2cbd5", lw=0.65, zorder=0)
    ax.axvline(0, color="#c2cbd5", lw=0.65, zorder=0)
    ax.tick_params(labelsize=8, colors="#48586b")
    ax.xaxis.label.set_size(9)
    ax.yaxis.label.set_size(9)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#b3bdca")
    ax.ticklabel_format(axis="y", style="plain", useOffset=False)


def draw(ax, signal, mode="transit", title=None):
    if mode == "orbit":
        xx, bb, lo, hi = signal["phase"], signal["orbit_bins"], -0.5, 0.5
        xlabel = "Orbital phase (transit = 0)"
        span = signal["duration_days"] / signal["period_days"] / 2
    else:
        xx, bb = signal["hours"], signal["transit_bins"]
        lo, hi = -signal["half_window_hours"], signal["half_window_hours"]
        xlabel = "Hours from supplied mid-transit"
        span = signal["duration_days"] * 12
    use = (xx >= lo) & (xx <= hi)
    ax.scatter(xx[use], signal["flux_ppm"][use], s=2, color=GREY, alpha=0.13,
               edgecolors="none", rasterized=True)
    ax.errorbar(bb["x"], bb["y"], yerr=bb["error"], fmt="o", ms=2.8,
                color=BLUE, ecolor=BLUE, elinewidth=0.65, capsize=0, zorder=3)
    ax.axvspan(-span, span, color=BLUE, alpha=0.055, zorder=0)
    ylo, yhi = limits([bb])
    ax.set_ylim(ylo, yhi)
    off = int(np.sum(use & ((signal["flux_ppm"] < ylo) | (signal["flux_ppm"] > yhi))))
    ax.text(0.99, 0.97, f"{int(use.sum()):,} cadences · {off:,} beyond y-range",
            transform=ax.transAxes, ha="right", va="top", fontsize=6.8, color="#69798d")
    axis_style(ax, xlabel, lo, hi)
    if title:
        ax.set_title(title, loc="left", fontsize=10, pad=11, color="#192c42")


def draw_parity(ax, signal):
    lo, hi = -signal["half_window_hours"], signal["half_window_hours"]
    both = []
    for remainder, color, label in [(0, BLUE, "Even events"), (1, ORANGE, "Odd events")]:
        use = signal["event_number"] % 2 == remainder
        b = bins(signal["hours"][use], signal["flux_ppm"][use], signal["error_ppm"][use], lo, hi, 50)
        both.append(b)
        ax.errorbar(b["x"], b["y"], yerr=b["error"], fmt="o", ms=2.6,
                    color=color, elinewidth=0.6, capsize=0, label=label)
    ax.set_ylim(*limits(both))
    axis_style(ax, "Hours from supplied mid-transit", lo, hi)
    ax.set_title("Odd / even events", loc="left", fontsize=11)
    ax.legend(frameon=False, fontsize=8)


def serial_bins(b):
    return {k: v.tolist() for k, v in b.items()}


def main():
    (OUT / "plots").mkdir(exist_ok=True)
    q, status = read(QUEUE / "queue.json"), read(QUEUE / "status.json")
    waiting = [e for e in q["entries"] if status["states"][e["boi_id"]]["stage"] == "NATIVE"]
    running = [e for e in q["entries"] if status["states"][e["boi_id"]]["stage"] == "NATIVE_RUNNING"]
    ranks = {e["boi_id"]: e for e in read(ROOT / "results/boi-validation/queued-candidate-screen-20261028/ranking.json")["signals"]}
    generated = datetime.now(ZoneInfo("Europe/Warsaw")).isoformat(timespec="seconds")
    signals, records = [], []
    for index, entry in enumerate(running + waiting, 1):
        boi = entry["boi_id"]
        base = Path(entry["psf_case"]) / "native-v3"
        config = read(base / "candidate.json")
        clock = config["recovered"]
        review = read(base / "input/input-review.json")
        photons = base / config["photometry"]
        assert sha(photons) == review["photons"]["sha256"], boi
        with np.load(photons, allow_pickle=False) as archive:
            assert str(archive["source_id"].item()) == config["source_id"]
            valid = archive["valid"]
            assert valid.dtype == bool
            time, flux, error, quarter = [np.array(archive[k][valid], dtype=float)
                                        for k in ("time_bkjd", "flux", "flux_err", "quarter")]
        assert np.isfinite([time, flux, error, quarter]).all() and np.all(error > 0)
        normalization = {}
        for qr in np.unique(quarter):
            use = quarter == qr
            baseline = float(np.median(flux[use]))
            assert np.isfinite(baseline) and baseline > 0
            flux[use] /= baseline
            error[use] /= baseline
            normalization[str(int(qr))] = baseline
        p, t0, duration = [float(clock[k]) for k in ("period_days", "epoch_bkjd", "duration_days")]
        assert 0 < duration < p
        phase_days = (time - t0 + p / 2) % p - p / 2
        phase, hours = phase_days / p, phase_days * 24
        y, err = (flux - 1) * 1e6, error * 1e6
        half_window = min(2 * duration, p / 2) * 24
        old = ranks.get(boi, {})
        kic = old.get("kic")
        if kic is None:
            primary = fits.getheader(review["original"]["path"])
            kic = primary.get("KEPLERID")
        kic = int(kic) if str(kic).strip().isdecimal() and int(kic) > 0 else None
        label = f"KIC {kic}" if kic else f"Gaia DR3 {config['source_id']}"
        if boi == "BOI-2104817618979591168-1":
            label = "TIC 1716526053"
        if boi == "BOI-2073666564790289664-3":
            label += " · signal 3"
        active = entry in running
        position = None if active else waiting.index(entry) + 1
        stage_label = "Fitting" if active else f"Waiting #{position}"
        s = dict(index=index, boi_id=boi, source_id=config["source_id"], label=label,
                 kic=kic, state="fitting" if active else "waiting", position=position,
                 stage_label=stage_label, period_days=p, epoch_bkjd=t0, duration_days=duration,
                 half_window_hours=half_window, phase=phase, hours=hours, flux_ppm=y,
                 error_ppm=err, event_number=np.floor((time - t0) / p + 0.5).astype(np.int64),
                 transit_bins=bins(hours, y, err, -half_window, half_window, 70),
                 orbit_bins=bins(phase, y, err, -0.5, 0.5, 200),
                 valid_cadences=len(time), quarters=len(normalization))
        signals.append(s)
        for mode in ("transit", "orbit"):
            fig, ax = plt.subplots(figsize=(5.8, 3.3), layout="constrained")
            draw(ax, s, mode)
            fig.savefig(OUT / f"plots/{boi}-{mode}.png", dpi=140, facecolor="white")
            plt.close(fig)
        fig, ax = plt.subplots(figsize=(5.8, 3.3), layout="constrained")
        draw_parity(ax, s)
        fig.savefig(OUT / f"plots/{boi}-parity.png", dpi=140, facecolor="white")
        plt.close(fig)
        fig, axes = plt.subplots(1, 3, figsize=(17, 5.2))
        draw(axes[0], s, "transit", "Transit close-up")
        draw(axes[1], s, "orbit", "Full orbital phase")
        draw_parity(axes[2], s)
        fig.suptitle(f"{label}  ·  {stage_label}\nP = {p:.8f} d   |   supplied duration = {duration*24:.3f} h   |   {boi}",
                     fontsize=13, color="#192c42")
        fig.subplots_adjust(left=0.055, right=0.99, bottom=0.20, top=0.76, wspace=0.28)
        fig.text(0.5, 0.014, "Delivered PSF_FLAT · quarter median normalization · supplied clock · all accepted cadences · no additional detrending or fitted model\nBlue/orange: inverse-variance bins with formal errors; grey: individual cadences. Pale band: supplied transit duration. Independent y scales.",
                 ha="center", fontsize=8, color="#5d6c7d")
        fig.savefig(OUT / f"plots/{boi}-detail.png", dpi=145, facecolor="white", bbox_inches="tight", pad_inches=0.16)
        plt.close(fig)
        record = {k: s[k] for k in ("index", "boi_id", "source_id", "label", "kic", "state", "position", "stage_label",
                                    "period_days", "epoch_bkjd", "duration_days", "valid_cadences", "quarters", "half_window_hours")}
        record.update(photons=str(photons), photons_sha256=review["photons"]["sha256"],
                      candidate=str(base / "candidate.json"), candidate_sha256=sha(base / "candidate.json"),
                      normalization_quarter_medians=normalization,
                      transit_bins=serial_bins(s["transit_bins"]), orbit_bins=serial_bins(s["orbit_bins"]))
        records.append(record)
        print(f"{index}/32 rendered {label} ({stage_label})", flush=True)

    sheets = []
    for start in range(0, len(signals), 12):
        group = signals[start:start + 12]
        nrows = int(np.ceil(len(group) / 3))
        fig, axes = plt.subplots(nrows, 3, figsize=(17.4, 3.55 * nrows + 1), squeeze=False,
                                 layout="constrained")
        for ax, s in zip(axes.flat, group):
            title = f"{s['index']:02d} · {s['label']} · {s['stage_label']}\nP = {s['period_days']:.6f} d  |  duration = {s['duration_days']*24:.2f} h"
            draw(ax, s, "transit", title)
            if s["kic"] == 8758214:
                ax.set_facecolor("#f5f1ff")
        for ax in list(axes.flat)[len(group):]:
            ax.set_visible(False)
        page = start // 12 + 1
        fig.suptitle(f"Pending PSF signals · {start+1}–{start+len(group)} of {len(signals)} · page {page}\n{len(waiting)} waiting + {len(running)} fitting | supplied clocks | quarter medians | independent y scales",
                     fontsize=15, color="#192c42")
        fig.get_layout_engine().set(rect=(0, 0.025, 1, 0.95))
        fig.text(0.5, 0.009, "Grey: accepted cadences. Blue: inverse-variance bins and formal errors. Pale band: supplied duration. Individual points outside the displayed y-range are counted in each panel.",
                 ha="center", fontsize=8, color="#5d6c7d")
        filename = f"matrix-page-{page}.png"
        fig.savefig(OUT / filename, dpi=155, facecolor="white", bbox_inches="tight", pad_inches=0.16)
        plt.close(fig)
        sheets.append(filename)

    manifest = dict(created_warsaw=generated, queue_status_utc=status["utc"],
                    waiting=len(waiting), fitting=len(running), total=len(signals),
                    queue=str(QUEUE / "queue.json"), queue_sha256=sha(QUEUE / "queue.json"),
                    status_snapshot=status, source="Authenticated staged PSF_FLAT input arrays",
                    method="Each delivered-quality-mask cadence is retained. Flux and error are divided by the median accepted flux of its quarter. Supplied discovery clocks; no fitted clock, additional detrending, clipping, companion masking or reclassification. Equal-width inverse-variance bins; formal errors assume independent delivered errors. All bins are visible. Individual cadences beyond the y-range are counted on each plot. Odd/even labels use the supplied epoch.",
                    matrix_pages=sheets, signals=records)
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(dict(total=len(signals), waiting=len(waiting), fitting=len(running), output=str(OUT)), indent=2))


if __name__ == "__main__":
    main()
