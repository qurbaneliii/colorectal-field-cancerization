"""The array-quality figures must show what their titles say."""
import re
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
CHECK = """
source("R/utils.R")
seen <- NULL
heatmap <- function(x, ..., scale = "row") seen <<- list(x = x, scale = scale)
correlation <- matrix(c(1, 0.9, 0.2, 0.9, 1, 0.4, 0.2, 0.4, 1), 3)
draw_sample_correlation(correlation, "test")
stopifnot(identical(seen$x, correlation), seen$scale == "none")
"""


def test_every_heatmap_states_its_scaling():
    """The default of heatmap() is to standardize rows, which once turned correlations into z-scores."""
    for path in (ROOT / "R").glob("*.R"):
        text = re.sub(r"#.*", "", path.read_text(encoding="utf-8"))
        for call in re.finditer(r"\bheatmap\((?!\))", text):
            assert 'scale = "none"' in text[call.start():call.start() + 200], path.name


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="R is not installed")
def test_correlation_heatmap_receives_unscaled_correlations():
    subprocess.run(["Rscript", "--vanilla", "-e", CHECK], cwd=ROOT, check=True)
