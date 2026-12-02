"""Writes the synthetic fixtures of tests/apps (run from anywhere): tiny.rda, ghcn_tiny.csv.gz,
usgs_page_0.csv, usgs_page_1.csv and sample.csv. Every byte is deterministic; no real data are used."""
import gzip
import io
from pathlib import Path

HERE = Path(__file__).resolve().parent
GLASS = [0.55, 0.74, 0.77, 0.81, 0.84, 0.93, 1.04, 1.11, 1.13, 1.24, 1.25, 1.27]


def ghcn_rows():
    # station, date, element, value (tenths), m-flag, q-flag, s-flag, time
    return [
        ("USX00000001", "19991231", "TMAX", "301", "", "", "7", ""),
        ("USX00000001", "20000101", "TMAX", "-12", "", "", "7", ""),
        ("USX00000001", "20000101", "PRCP", "254", "", "", "7", ""),
        ("USX00000001", "20000102", "TMAX", "999", "", "X", "7", ""),     # quality flag: dropped
        ("USX00000001", "20000102", "SNOW", "5", "", "", "7", ""),         # other element: dropped
        ("USX00000002", "20000102", "TMAX", "100", "", "", "7", ""),       # other station: dropped
        ("USX00000001", "20000103", "TMAX", "355", "", "", "7", ""),
        ("USX00000001", "20010101", "TMAX", "400", "", "", "7", ""),       # after the end date: dropped
    ]


def write_ghcn(path):
    text = "".join(",".join(r) + "\n" for r in ghcn_rows()).encode("ascii")
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0) as gz:
        gz.write(text)
    path.write_bytes(buf.getvalue())


def write_usgs(dirpath):
    head = "id,time,value,unit_of_measure,approval_status,qualifier\n"
    (dirpath / "usgs_page_0.csv").write_bytes((head + "a,2000-01-02,120,ft^3/s,Approved,\n"
                                               "b,2000-01-01,100,ft^3/s,Approved,\n").encode("utf-8"))
    (dirpath / "usgs_page_1.csv").write_bytes((head + "c,2000-01-02,120,ft^3/s,Approved,\n"
                                               "d,2000-01-03,,ft^3/s,Provisional,\n"
                                               "e,2000-01-04,90,ft^3/s,Provisional,\n").encode("utf-8"))


def write_rda(path):
    import numpy as np
    import rdata
    rdata.write_rda(str(path), {"glass": np.array(GLASS)}, compression=None)


def write_sample(path):
    rows = ["id,strength"] + [f"{i + 1},{v}" for i, v in enumerate(GLASS)] + ["13,"]
    path.write_bytes(("\n".join(rows) + "\n").encode("utf-8"))


def main():
    write_ghcn(HERE / "ghcn_tiny.csv.gz")
    write_usgs(HERE)
    write_sample(HERE / "sample.csv")
    try:
        write_rda(HERE / "tiny.rda")
    except ImportError:
        print("rdata is not installed: tiny.rda not written")
    print("fixtures written to", HERE)


if __name__ == "__main__":
    main()
