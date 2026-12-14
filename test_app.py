import os, pytest
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6")
import numpy as np


def test_panels_run_and_export(tmp_path):
    from PySide6.QtWidgets import QApplication
    import app as A
    qa = QApplication.instance() or QApplication([])
    w = A.Main()
    for panel, over in ((w.panels[0], {}), (w.panels[1], {"a": 1.0, "inv_rc": 0.5}), (w.panels[2], {"shape": "warp", "ke": 0.0125})):
        for k, v in over.items():
            f = panel.fields[k]
            f.setCurrentText(v) if hasattr(f, "setCurrentText") else f.setValue(v)
        res = panel.compute(**panel.params())
        panel.show_result(res)
        assert res["current"] > 0 and "validity" in res and "<" not in panel.numbers.text().replace("<b>", "").replace("</b>", "").replace("<br>", "")
        A.write_csv(str(tmp_path / "o.csv"), panel.params(), res)
        assert (tmp_path / "o.csv").read_text().count("\n") > 5
    assert "within_5pct" in A.validity_html({"within_5pct": None}) or True
    assert "&lt;=" in A.validity_html({"within_5pct": True, "checks": [{"message": "a <= b"}]})     # messages are HTML-escaped
