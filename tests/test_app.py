"""Smoke test: every Streamlit page function renders without an exception (precomputed results)."""
from pathlib import Path
from streamlit.testing.v1 import AppTest

ROOT = str(Path(__file__).resolve().parents[1])
PAGES = ['page_overview', 'page_model', 'page_stage1', 'page_studies', 'page_library', 'page_stage2',
         'page_verification', 'page_theory', 'page_decision', 'page_log']


def _script(root, name):
    import sys
    sys.path.insert(0, root)
    import app_pages
    getattr(app_pages, name)()


def test_pages_render():
    for name in PAGES:
        at = AppTest.from_function(_script, args=(ROOT, name), default_timeout=180)
        at.run()
        assert not at.exception, f'{name}: {at.exception}'


def test_entry_point_runs():
    at = AppTest.from_file(str(Path(ROOT) / 'app.py'), default_timeout=180)
    at.run()
    assert not at.exception
