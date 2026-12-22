"""Small client for VizieR tables (Harvard mirror)."""
import time

import pandas as pd
import requests

URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def parse(text):
    """Rows of every table in a VizieR tab-separated answer."""
    lines, tables, i = text.split("\n"), [], 0
    while i < len(lines):
        if lines[i].startswith("---") and i >= 2:
            head, rows = lines[i - 2].split("\t"), []
            i += 1
            while i < len(lines) and lines[i].strip() and not lines[i].startswith("#"):
                rows.append([x.strip() for x in lines[i].split("\t")])
                i += 1
            tables.append(pd.DataFrame(rows, columns=[h.strip() for h in head]))
        i += 1
    return pd.concat(tables, ignore_index=True) if tables else pd.DataFrame()


def query(params, tries=4):
    for attempt in range(tries):
        try:
            r = requests.post(URL, data=params, timeout=200)
            r.raise_for_status()
            return parse(r.text)
        except requests.RequestException:
            if attempt == tries - 1:
                raise
            time.sleep(4)
