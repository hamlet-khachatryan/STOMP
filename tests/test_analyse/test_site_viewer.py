import json
import re

from analyse.site_viewer import write_site_viewer


def test_write_site_viewer_embeds_json_safely(tmp_path):
    data = {"format": 1, "stem": "x</script><script>alert(1)</script>", "atoms": [["A", "1", "HOH", "O", "", "O", 0.0, 0.0, 0.0, False]],
            "bonds": [], "units": [], "omission": [], "sites": []}
    json_path = tmp_path / "x_site_dependence.json"
    json_path.write_text(json.dumps(data))

    page = write_site_viewer(json_path).read_text(encoding="utf-8")

    assert "/*SITE_DATA*/" not in page
    embedded = re.search(r'<script type="application/json" id="site-data">(.*?)</script>', page, re.S).group(1)
    assert json.loads(embedded) == data
