from __future__ import annotations

import gzip
import hashlib
import shutil
from collections.abc import Sequence
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
from scipy import stats


def ensure_dir(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    return path


def read_table(path: Path, **kwargs) -> pd.DataFrame:
    separator = "\t" if path.suffix in {".tsv", ".txt"} else ","
    return pd.read_csv(path, sep=separator, keep_default_na=False, **kwargs)


def write_table(frame: pd.DataFrame, path: Path) -> None:
    ensure_dir(path.parent)
    separator = "\t" if path.suffix == ".tsv" else ","
    frame.to_csv(path, sep=separator, index=False, na_rep="", encoding="utf-8-sig")


def sha256(path: Path, chunk_size: int = 1 << 20) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(chunk_size), b""):
            digest.update(block)
    return digest.hexdigest()


def materialize_input(url: str, target: Path, expected_sha256: str, decompress_gzip: bool = False) -> None:
    if target.exists():
        if sha256(target) != expected_sha256:
            raise ValueError(f"Input checksum mismatch: {target}")
        return
    ensure_dir(target.parent)
    partial = Path(f"{target}.download")
    try:
        with urlopen(url) as response, partial.open("wb") as destination:
            if decompress_gzip:
                with gzip.GzipFile(fileobj=response) as source:
                    shutil.copyfileobj(source, destination, length=1 << 20)
            else:
                shutil.copyfileobj(response, destination, length=1 << 20)
        if sha256(partial) != expected_sha256:
            raise ValueError(f"Downloaded input checksum mismatch: {target}")
        partial.replace(target)
    finally:
        partial.unlink(missing_ok=True)


def ensure_inputs(root: Path, specs: Sequence[tuple[str, str, str, bool]]) -> None:
    for relative_path, url, checksum, decompress_gzip in specs:
        materialize_input(url, root / relative_path, checksum, decompress_gzip)


def _open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.suffix == ".gz" else path.open(
        "rt", encoding="utf-8", errors="replace"
    )


def read_geo_matrix(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    begin = end = None
    with _open_text(path) as handle:
        for line_number, line in enumerate(handle):
            marker = line.rstrip("\r\n")
            if marker == "!series_matrix_table_begin":
                begin = line_number
            elif marker == "!series_matrix_table_end":
                end = line_number
                break
    if begin is None or end is None or end <= begin + 1:
        raise ValueError(f"Incomplete GEO series matrix: {path}")
    table = pd.read_csv(path, sep="\t", skiprows=begin + 1, nrows=end - begin - 2, quotechar='"', low_memory=False)
    features = table.iloc[:, 0].astype(str).to_numpy()
    samples = table.columns[1:].astype(str).str.strip('"').to_numpy()
    expression = table.iloc[:, 1:].to_numpy(float)
    if expression.shape != (len(features), len(samples)):
        raise ValueError(f"Expression dimension mismatch: {path}")
    return features, samples, expression


def aggregate_features(
    feature_ids: Sequence[str], expression: np.ndarray, mapping: pd.DataFrame, id_column: str = "gene_symbol"
) -> tuple[np.ndarray, np.ndarray]:
    if len(set(map(str, feature_ids))) != len(feature_ids):
        raise ValueError("Expression feature identifiers are duplicated")
    position = pd.Series(np.arange(len(feature_ids)), index=np.asarray(feature_ids, dtype=str))
    use = mapping[["probe_id", id_column]].astype(str).drop_duplicates()
    use = use.loc[use.probe_id.isin(position.index) & use[id_column].ne("")]
    if use.probe_id.duplicated().any():
        raise ValueError("Ambiguous probe identifiers remain in the frozen mapping")
    rows = position.loc[use.probe_id].to_numpy(int)
    frame = pd.DataFrame(expression[rows], index=use[id_column].to_numpy(str))
    aggregated = frame.groupby(level=0, sort=True).mean()
    return aggregated.index.to_numpy(str), aggregated.to_numpy(float)


def percentile_ranks(expression: np.ndarray) -> np.ndarray:
    matrix = np.asarray(expression, dtype=float)
    if matrix.ndim != 2 or not np.all(np.isfinite(matrix)):
        raise ValueError("Rank input must be a finite genes-by-samples matrix")
    return stats.rankdata(matrix, axis=0, method="average") / matrix.shape[0]
