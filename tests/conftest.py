import os

import matplotlib

matplotlib.use("Agg")


def network_ok():
    if os.environ.get("SURVML_OFFLINE"):
        return False
    import urllib.request

    from survml.datasets import data_home

    if (data_home() / "rotterdam.csv").exists():
        return True
    try:
        urllib.request.urlopen("https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/master/README.md",
                               timeout=5)
        return True
    except Exception:  # noqa: BLE001
        return False
