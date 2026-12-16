"""The release stamps its version into the package and citation files."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "io"))
import increaseHumanGEMVersion as release  # noqa: E402


def _tree(root):
    (root / "human_gem").mkdir()
    (root / "pyproject.toml").write_text('[project]\nname = "human-gem"\nversion = "2.1.0"\n', encoding="utf-8")
    (root / "human_gem" / "__init__.py").write_text('__version__ = "2.1.0"\n', encoding="utf-8")
    (root / "citation.cff").write_text("title: Human-GEM\nversion: 2.1.0\ndate-released: 2026-09-30\n",
                                       encoding="utf-8")
    return root


def test_stamp_version_files(tmp_path):
    release.stamp_version_files("2.2.0", "2026-11-01", _tree(tmp_path))
    assert 'version = "2.2.0"' in (tmp_path / "pyproject.toml").read_text()
    assert '__version__ = "2.2.0"' in (tmp_path / "human_gem" / "__init__.py").read_text()
    cff = (tmp_path / "citation.cff").read_text()
    assert "version: 2.2.0" in cff and "date-released: 2026-11-01" in cff


def test_stamp_refuses_a_file_without_its_line_and_writes_nothing(tmp_path):
    _tree(tmp_path)
    (tmp_path / "citation.cff").write_text("title: Human-GEM\n", encoding="utf-8")
    with pytest.raises(ValueError, match="citation.cff"):
        release.stamp_version_files("2.2.0", "2026-11-01", tmp_path)
    assert 'version = "2.1.0"' in (tmp_path / "pyproject.toml").read_text()


def _release_tree(root, version="2.2.0", date="2026-11-01"):
    """A tree as the release build leaves it: version.txt, model metadata, stamps."""
    _tree(root)
    (root / "model").mkdir()
    (root / "model" / "Human-GEM.yml").write_text(
        "!!omap\n- metaData: !!omap\n  - id: HumanGEM\n"
        f"  - version: {version}\n  - date: \"{date}\"\n  - defaultLB: -1000.0\n"
        "- metabolites:\n  - !!omap\n    - id: MAM00001c\n    - version: not metadata\n",
        encoding="utf-8")
    (root / "version.txt").write_text(version, encoding="utf-8")
    release.stamp_version_files(version, date, root)
    return root


def test_check_stamps_passes_on_a_stamped_release(tmp_path):
    assert release.check_version_stamps(_release_tree(tmp_path)) == []


def test_check_stamps_reports_a_file_left_on_the_previous_version(tmp_path):
    # The 2.2.0 build stamped these files but its commit left them out.
    _release_tree(tmp_path)
    (tmp_path / "citation.cff").write_text("title: Human-GEM\nversion: 2.1.0\ndate-released: 2026-09-30\n",
                                           encoding="utf-8")
    problems = release.check_version_stamps(tmp_path)
    assert len(problems) == 2 and all(p.startswith("citation.cff") for p in problems)


def test_check_stamps_reports_model_metadata_on_another_version(tmp_path):
    _release_tree(tmp_path)
    (tmp_path / "version.txt").write_text("2.3.0\n", encoding="utf-8")
    problems = release.check_version_stamps(tmp_path)
    assert any("metaData version is 2.2.0" in p for p in problems)
    assert any(p.startswith("pyproject.toml") for p in problems)


def test_check_stamps_without_version_txt(tmp_path):
    assert release.check_version_stamps(_tree(tmp_path)) == ["version.txt not found"]


def test_the_repository_files_carry_one_version():
    root = Path(__file__).resolve().parents[3]
    if not (root / "pyproject.toml").is_file():
        pytest.skip("not a full checkout")
    import re
    found = {
        re.search(r'(?m)^version = "([^"]*)"', (root / "pyproject.toml").read_text()).group(1),
        re.search(r'(?m)^__version__ = "([^"]*)"', (root / "human_gem" / "__init__.py").read_text()).group(1),
        re.search(r"(?m)^version: (.*)$", (root / "citation.cff").read_text()).group(1).strip(),
    }
    assert len(found) == 1, found
