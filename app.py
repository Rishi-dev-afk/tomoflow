"""tomoflow desktop program (PySide6 + matplotlib). Thin interface on tomoflow_api: it adds no physics.
Every result is shown together with its validity statement (measured against the kinetic solvers; see PROJECT.md): green = inside the range that was
measured, amber = no measurement for these parameters, red = outside the measured accuracy range.  Run: python app.py
Build for Windows: see README_WINDOWS.md (not built or tested on Windows by the author of this file)."""
import csv
import html
import sys
import numpy as np
from PySide6.QtCore import Qt, QThread, Signal
from PySide6.QtWidgets import (QTextBrowser, QApplication, QMainWindow, QWidget, QTabWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QDoubleSpinBox, QSpinBox, QComboBox,
                               QPushButton, QLabel, QTextEdit, QFileDialog, QMessageBox, QGroupBox, QSplitter)
import matplotlib
matplotlib.use("QtAgg")
matplotlib.rcParams.update({"font.size": 8, "axes.titlesize": 9, "legend.fontsize": 7, "figure.dpi": 100})
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
import tomoflow_api as T
import shapes

LIMITS = """<h3>What this program computes</h3>
<p>Asymptotic (small even-mode Knudsen number ke) solutions of the tomographic electron flow of Ben-Shachar and Hofmann (arXiv 2503.14461), for
diffuse walls, in a straight channel, a ring (annulus of width 1) and a cosine-type constriction. Lengths are in units of the device width. ke = l_e / W,
ko = l_o / W, G = sqrt(l_e l_MR) / W; inv_rc = W / R_c (magnetic field); p selects the odd-mode rates (0 = constant, 4 = Eq. 12 of the paper).
Results are <b>theory</b> (asymptotic), checked against separate kinetic solvers; they are not experimental data.</p>
<h3>Where it has been checked (measured against the kinetic solvers)</h3>
<ul>
<li><b>Channel, B = 0, p = 0:</b> table of the largest ke with error &lt;= 5% for G 0.25-1, ko 0.5-4 (150 points). Outside: no information.</li>
<li><b>Channel with field or p = 4:</b> reproduces the paper's Fig. 6 and Fig. 9 once; Hall field 3-6% above kinetic at ke = 0.075. No accuracy table.</li>
<li><b>Ring, B = 0:</b> empirical rule ke ko / a &lt;= 0.025 and ke ko / G^2 &lt;= 0.4 (about 5%); fitted, not derived.</li>
<li><b>Ring with field:</b> measured only at a = 1, ko = G = 2: error &lt;= 0.6% (krc = ko/rc = 1) and &lt;= 0.15% (krc = 3) for ke &lt;= 0.025. Hall field: about 1% of the central value, same range.</li>
<li><b>Constriction, B = 0:</b> measured for three neck shapes at a = 0.15, L = 2, ko = G = 2: error 0.6-4.4% for ke 0.003-0.0125, falling roughly like ke.</li>
<li><b>Constriction with field:</b> one converged point (+1.6% at ke = 0.025, krc = 1). Velocity near the walls is <b>not</b> verified (up to 1-3% of the peak velocity in a deep neck). p = 4 untested in 2D. No Hall field.</li>
</ul>
<h3>Known open issues</h3>
<ul>
<li>Ring: a small ke^1.5 discrepancy between theory and kinetic current is unexplained; it looks like higher-order (ke^2) terms plus at most a small genuine piece (PROJECT.md).</li>
<li>Walls must be mirror symmetric (y = +-h(x)); only diffuse walls; no p other than 0 and 4.</li>
<li>This is research software: not validated against experiment.</li>
</ul>"""


class Worker(QThread):
    done = Signal(object)
    failed = Signal(str)

    def __init__(self, fn, kwargs):
        super().__init__()
        self.fn, self.kwargs = fn, kwargs

    def run(self):
        try:
            self.done.emit(self.fn(**self.kwargs))
        except Exception as e:           # shown to the user, never swallowed
            self.failed.emit(f"{type(e).__name__}: {e}")


def spin(lo, hi, val, dec=4, step=None):
    w = QDoubleSpinBox()
    w.setDecimals(dec)
    w.setRange(lo, hi)
    w.setValue(val)
    w.setSingleStep(step or 10 ** -(dec - 1))
    return w


class Panel(QWidget):
    """One geometry: parameter form, Run button, plots, numbers, validity box."""
    title = ""

    def __init__(self):
        super().__init__()
        self.result = None
        self.worker = None
        self.form = QFormLayout()
        self.fields = {}
        self.build_fields()
        box = QGroupBox("Parameters")
        box.setLayout(self.form)
        self.run_btn = QPushButton("Run")
        self.run_btn.clicked.connect(self.run)
        self.csv_btn = QPushButton("Export CSV")
        self.csv_btn.clicked.connect(self.export_csv)
        self.png_btn = QPushButton("Save plot")
        self.png_btn.clicked.connect(self.save_png)
        self.numbers = QLabel("")
        self.numbers.setTextFormat(Qt.RichText)
        self.numbers.setWordWrap(True)
        self.validity = QTextBrowser()
        self.validity.setHtml("Press Run.")
        left = QVBoxLayout()
        left.addWidget(box)
        left.addWidget(self.run_btn)
        row = QHBoxLayout()
        row.addWidget(self.csv_btn)
        row.addWidget(self.png_btn)
        left.addLayout(row)
        left.addWidget(self.numbers)
        left.addStretch(1)
        lw = QWidget()
        lw.setLayout(left)
        lw.setMaximumWidth(330)
        self.fig = Figure(figsize=(7, 4.5))
        self.canvas = FigureCanvasQTAgg(self.fig)
        right = QVBoxLayout()
        right.addWidget(self.canvas, 4)
        vbox = QGroupBox("Validity (what has been measured)")
        vl = QVBoxLayout()
        vl.addWidget(self.validity)
        vbox.setLayout(vl)
        right.addWidget(vbox, 2)
        rw = QWidget()
        rw.setLayout(right)
        lay = QHBoxLayout(self)
        lay.addWidget(lw)
        lay.addWidget(rw, 1)

    def add(self, key, label, widget):
        self.fields[key] = widget
        self.form.addRow(label, widget)

    def params(self):
        out = {}
        for k, w in self.fields.items():
            out[k] = w.currentText() if isinstance(w, QComboBox) else w.value()
        return out

    def run(self):
        self.run_btn.setEnabled(False)
        self.run_btn.setText("Running ...")
        self.worker = Worker(self.compute, self.params())
        self.worker.done.connect(self.finish)
        self.worker.failed.connect(self.fail)
        self.worker.start()

    def fail(self, msg):
        self.run_btn.setEnabled(True)
        self.run_btn.setText("Run")
        QMessageBox.warning(self, "Calculation failed", msg)

    def finish(self, res):
        self.run_btn.setEnabled(True)
        self.run_btn.setText("Run")
        self.show_result(res)

    def show_result(self, res):
        self.result = res
        self.fig.clear()
        self.plot(res)
        self.fig.tight_layout()
        self.canvas.draw()
        self.numbers.setText(self.summary(res))
        self.validity.setHtml(validity_html(res["validity"]))

    def export_csv(self):
        if self.result is None:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export CSV", f"{self.title.lower()}.csv", "CSV (*.csv)")
        if path:
            write_csv(path, self.params(), self.result)

    def save_png(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save plot", f"{self.title.lower()}.png", "PNG (*.png)")
        if path:
            self.fig.savefig(path, dpi=200)


def validity_html(v):
    w = v.get("within_5pct")
    if w is True:
        colour, head = "#1b7f3b", "Inside the range where this model was checked against the kinetic solver."
    elif w is False:
        colour, head = "#b00020", "OUTSIDE the range where the error is within about 5%: treat the numbers as unreliable."
    else:
        colour, head = "#a86400", "No accuracy measurement exists for these parameters: the numbers are theory only."
    e = html.escape
    items = "".join(f"<li>{e(c['message'])}</li>" for c in v.get("checks", []))
    extra = v.get("hall_field_note")
    return (f"<p style='color:{colour}'><b>{e(head)}</b></p><p>Model: {e(str(v.get('model', '')))}<br>Source: {e(str(v.get('source', '')))}</p><ul>{items}</ul>"
            + (f"<p>{e(extra)}</p>" if extra else ""))


def write_csv(path, params, res):
    arrays = {k: np.asarray(v) for k, v in res.items() if isinstance(v, (np.ndarray, list)) and np.ndim(v) == 1}
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["# tomoflow output (theory); parameters:"] + [f"{k}={v}" for k, v in params.items()])
        for k, v in res.items():
            if np.ndim(v) == 0 and k != "validity":
                w.writerow([f"# {k}", v])
        w.writerow(["# validity (within_5pct; None = no measurement)", res["validity"].get("within_5pct"), res["validity"].get("source", "")])
        for n in sorted({len(a) for a in arrays.values()}):          # one block per array length, so columns of one block share their rows
            blk = {k: a for k, a in arrays.items() if len(a) == n}
            w.writerow([])
            w.writerow(list(blk))
            for i in range(n):
                w.writerow([blk[k][i] for k in blk])


class ChannelPanel(Panel):
    title = "Channel"

    def build_fields(self):
        self.add("ke", "ke (even Knudsen)", spin(1e-4, 1.0, 0.0125, 5, 0.005))
        self.add("ko", "ko (odd Knudsen)", spin(0.05, 20, 2.0, 3, 0.1))
        self.add("G", "G (Gurzhi)", spin(0.05, 50, 2.0, 3, 0.1))
        self.add("inv_rc", "inv_rc = W / R_c (field)", spin(0, 20, 0.0, 3, 0.1))
        p = QComboBox()
        p.addItems(["0", "4"])
        self.add("p", "p (odd rates)", p)

    def compute(self, ke, ko, G, inv_rc, p):
        res = T.channel_solve(ke, ko, G, 201, inv_rc, int(p))
        if "hall_field" in res:                                  # T0 diverges at the wall; compared with kinetic only for |x| < 0.47
            hf = np.array(res["hall_field"], float)
            hf[np.abs(res["y"]) > 0.47] = np.nan
            res["hall_field"] = hf
        return res

    def plot(self, r):
        hall = "hall_field" in r
        ax = self.fig.add_subplot(1, 2 if hall else 1, 1)
        ax.plot(r["y"], r["u_hydrodynamic"], "--", label="hydrodynamic (no slip)")
        ax.plot(r["y"], r["u_tomographic"], label="tomographic")
        ax.set_xlabel("x / W")
        ax.set_ylabel("u")
        ax.set_title("Velocity profile")
        ax.legend()
        if hall:
            a2 = self.fig.add_subplot(1, 2, 2)
            a2.plot(r["y"], r["hall_field"])
            a2.set_xlabel("x / W")
            a2.set_ylabel("-d(delta mu)/dx")
            a2.set_title("Hall field (not shown within 0.03 W of a wall)")

    def summary(self, r):
        return (f"Current: <b>{r['current']:.5f}</b><br>Hydrodynamic: {r['current_hydrodynamic']:.5f}<br>"
                f"Ratio: {r['current'] / r['current_hydrodynamic']:.4f}")


class RingPanel(Panel):
    title = "Ring"

    def build_fields(self):
        self.add("a", "a (inner radius / W)", spin(0.1, 50, 1.0, 3, 0.1))
        self.add("ke", "ke (even Knudsen)", spin(1e-4, 1.0, 0.0125, 5, 0.005))
        self.add("ko", "ko (odd Knudsen)", spin(0.05, 20, 2.0, 3, 0.1))
        self.add("G", "G (Gurzhi)", spin(0.05, 50, 2.0, 3, 0.1))
        self.add("inv_rc", "inv_rc = W / R_c (field)", spin(0, 20, 0.0, 3, 0.1))
        p = QComboBox()
        p.addItems(["0", "4"])
        self.add("p", "p (odd rates)", p)

    def compute(self, a, ke, ko, G, inv_rc, p):
        return T.ring_solve(a, ke, ko, G, inv_rc, int(p))

    def plot(self, r):
        hall = "hall_field" in r
        ax = self.fig.add_subplot(1, 2 if hall else 1, 1)
        ax.plot(r["r_bulk"], r["u_hydrodynamic"], "--", label="hydrodynamic (leading order)")
        ax.plot(r["r_bulk"], r["u_bulk"], label="bulk, with slip correction")
        ax.set_xlabel("r / W")
        ax.set_ylabel("u_theta")
        ax.set_title("Azimuthal velocity (bulk)")
        ax.legend()
        if hall:
            a2 = self.fig.add_subplot(1, 2, 2)
            a2.plot(r["r"], r["hall_field_bulk_only"], "--", label="bulk")
            a2.plot(r["r"], r["hall_field"], label="with wall layer")
            a2.set_xlabel("r / W")
            a2.set_ylabel("-d(delta mu)/dr")
            a2.set_title("Radial Hall field")
            a2.legend()

    def summary(self, r):
        return (f"Current: <b>{r['current']:.5f}</b><br>Hydrodynamic: {r['current_hydrodynamic']:.5f}<br>"
                f"Ratio: {r['current'] / r['current_hydrodynamic']:.4f}")


class ConstrictionPanel(Panel):
    title = "Constriction"

    def build_fields(self):
        sh = QComboBox()
        sh.addItems(["cos", "sq", "warp"])
        self.add("shape", "neck shape", sh)
        self.add("a", "a (depth, neck = 1 - a)", spin(0.01, 0.6, 0.15, 3, 0.05))
        self.add("L", "L (period / W)", spin(0.5, 20, 2.0, 3, 0.5))
        self.add("ke", "ke (even Knudsen)", spin(1e-3, 1.0, 0.0125, 5, 0.005))
        self.add("ko", "ko (odd Knudsen)", spin(0.05, 20, 2.0, 3, 0.1))
        self.add("G", "G (Gurzhi)", spin(0.05, 50, 2.0, 3, 0.1))
        self.add("inv_rc", "inv_rc = W / R_c (field)", spin(0, 20, 0.0, 3, 0.1))
        p = QComboBox()
        p.addItems(["0", "4"])
        self.add("p", "p (odd rates)", p)

    def compute(self, shape, a, L, ke, ko, G, inv_rc, p):
        res = T.constriction_solve(a=a, ke=ke, ko=ko, G=G, L=L, inv_rc=inv_rc, p=int(p), shape=shape)
        x = np.linspace(0, L, 201)
        res["x"] = x
        res["wall_h"] = shapes.make(shape, a, L)(x)[0]
        return res

    def plot(self, r):
        ax = self.fig.add_subplot(1, 2, 1)
        ax.fill_between(r["x"], -r["wall_h"], r["wall_h"], alpha=0.3)
        ax.plot(r["x"], r["wall_h"], "k")
        ax.plot(r["x"], -r["wall_h"], "k")
        ax.set_xlabel("x / W")
        ax.set_ylabel("y / W")
        ax.set_aspect("equal")
        ax.set_title("Geometry (one period)")
        a2 = self.fig.add_subplot(1, 2, 2)
        names = ["hydrodynamic", "bulk only", "with wall layer"]
        vals = [r["current_hydrodynamic"], r["current_bulk_only"], r["current"]]
        a2.bar(names, vals, color=["#999", "#6a9", "#27a"])
        a2.set_ylabel("current")
        a2.set_title("Current")
        a2.tick_params(axis="x", labelsize=8)

    def summary(self, r):
        return (f"Current: <b>{r['current']:.5f}</b><br>Hydrodynamic: {r['current_hydrodynamic']:.5f}<br>"
                f"Bulk only: {r['current_bulk_only']:.5f}<br>Ratio: {r['current'] / r['current_hydrodynamic']:.4f}")


class Main(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("tomoflow: tomographic electron flow (research software)")
        self.resize(1150, 720)
        tabs = QTabWidget()
        self.panels = [ChannelPanel(), RingPanel(), ConstrictionPanel()]
        for p in self.panels:
            tabs.addTab(p, p.title)
        lim = QTextEdit()
        lim.setReadOnly(True)
        lim.setHtml(LIMITS)
        tabs.addTab(lim, "Limits and checks")
        self.setCentralWidget(tabs)


def main():
    app = QApplication(sys.argv)
    w = Main()
    w.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
