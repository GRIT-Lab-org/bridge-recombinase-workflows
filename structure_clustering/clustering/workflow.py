# Contributors: Zi Jia Goh and Siyou He
"""Shared implementation for the five numbered structure-clustering stages."""

import argparse
import csv
import hashlib
import itertools
import json
import re
import shutil
import subprocess
import sys
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

import gemmi
import numpy as np
import pandas as pd
import scipy
from scipy.cluster.hierarchy import is_valid_linkage, linkage, to_tree
from scipy.spatial.distance import squareform

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
VERSION = "1.0.0"


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


@contextmanager
def recorded_run(output, stage, **parameters):
    output = Path(output).resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError(f"Choose a new or empty output directory: {output}")
    output.mkdir(parents=True, exist_ok=True)
    metadata = {
        "stage": stage, "status": "running", "version": VERSION,
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "workflow_sha256": sha256(__file__), "parameters": parameters,
        "versions": {"python": sys.version, "numpy": np.__version__,
                     "pandas": pd.__version__, "scipy": scipy.__version__, "gemmi": gemmi.__version__},
    }
    path = output / "run.json"
    path.write_text(json.dumps(metadata, indent=2) + "\n")
    try:
        yield metadata
        metadata["status"] = "complete"
    except Exception as error:
        metadata.update(status="failed", error=str(error))
        raise
    finally:
        metadata["finished_utc"] = datetime.now(timezone.utc).isoformat()
        path.write_text(json.dumps(metadata, indent=2) + "\n")


def protein_id(path):
    return re.sub(r"_model(?:_\d+)?$", "", re.sub(r"^fold_", "", Path(path).stem))


def discover(input_dir):
    input_dir = Path(input_dir).resolve()
    if not input_dir.is_dir():
        raise ValueError(f"Input directory does not exist: {input_dir}")
    files = sorted(input_dir.rglob("*.cif"))
    if not files:
        raise ValueError(f"No CIF files found in {input_dir}; supply one selected model per protein")
    names = [protein_id(path) for path in files]
    if len(set(names)) != len(names):
        raise ValueError("Duplicate protein IDs; supply only one selected model per protein")
    return files, names


def mean_atom_plddt(path):
    document = gemmi.cif.read_file(str(path))
    if len(document) != 1:
        raise ValueError(f"Expected one CIF data block: {path}")
    block = document.sole_block()
    models = set(block.find_values("_atom_site.pdbx_PDB_model_num"))
    if len(models) > 1:
        raise ValueError(f"Multiple structural models in CIF: {path}")
    values = list(block.find_values("_atom_site.B_iso_or_equiv"))
    if not values:
        raise ValueError(f"Missing atom pLDDTs (_atom_site.B_iso_or_equiv): {path}")
    try:
        scores = [float(value) for value in values]
    except ValueError as error:
        raise ValueError(f"Missing or nonnumeric atom pLDDTs: {path}") from error
    if not all(np.isfinite(value) and 0 <= value <= 100 for value in scores):
        raise ValueError(f"Atom pLDDTs must be finite values in [0, 100]: {path}")
    return sum(scores) / len(scores), len(scores)


def filter_plddt(input_dir, output, threshold=70):
    if not np.isfinite(threshold) or not 0 <= threshold <= 100:
        raise ValueError("pLDDT threshold must be in [0, 100]")
    files, names = discover(input_dir)
    output = Path(output).resolve()
    with recorded_run(output, "01_filter_plddt", input=str(Path(input_dir).resolve()),
                      threshold=threshold, metric="mean of all atom pLDDTs in the CIF") as metadata:
        selected_dir = output / "cif"
        selected_dir.mkdir()
        retained = 0
        with (output / "plddt_filter.tsv").open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["protein_id", "source_path", "source_sha256", "mean_atom_plddt",
                             "atom_count", "retained"])
            for path, name in zip(files, names):
                score, count = mean_atom_plddt(path)
                keep = score >= threshold
                writer.writerow([name, str(path), sha256(path), score, count, keep])
                if keep:
                    shutil.copyfile(path, selected_dir / path.name)
                    retained += 1
        metadata.update(input_structures=len(files), retained_structures=retained)
    print(f"01: retained {retained}/{len(files)} structures at mean atom pLDDT >= {threshold}", flush=True)
    return selected_dir


def parse_scores(output):
    scores = re.findall(r"^TM-score=\s*([0-9.eE+-]+)", output, re.MULTILINE)
    if len(scores) != 2:
        raise ValueError(f"Expected two TM-score lines; found {len(scores)}")
    values = tuple(map(float, scores))
    if not all(np.isfinite(value) and 0 <= value <= 1 for value in values):
        raise ValueError(f"Invalid TM-scores: {scores}")
    return values


def align_pair(binary, files, pair, timeout, logs_dir=None):
    i, j = pair
    try:
        result = subprocess.run([binary, str(files[i]), str(files[j])], capture_output=True,
                                text=True, check=True, timeout=timeout)
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f"TM-align failed for {files[i].name} vs {files[j].name}: "
                           f"exit {error.returncode}; {error.stderr.strip()}") from error
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(f"TM-align timed out for {files[i].name} vs {files[j].name}") from error
    if logs_dir is not None:
        (logs_dir / f"{i:05d}_{j:05d}.txt").write_text(result.stdout)
    try:
        tm1, tm2 = parse_scores(result.stdout)
    except ValueError as error:
        raise ValueError(f"{files[i].name} vs {files[j].name}: {error}") from error
    return i, j, tm1, tm2


def bounded_results(function, pairs, jobs):
    iterator = iter(pairs)
    with ThreadPoolExecutor(max_workers=jobs) as executor:
        pending = {executor.submit(function, pair) for pair in itertools.islice(iterator, jobs * 2)}
        while pending:
            completed, pending = wait(pending, return_when=FIRST_COMPLETED)
            for future in completed:
                yield future.result()
                pair = next(iterator, None)
                if pair is not None:
                    pending.add(executor.submit(function, pair))


def pairwise_tmalign(input_dir, output, tmalign="TMalign", jobs=4, timeout=600,
                     score_decimals=None, save_alignments=False):
    if jobs < 1 or not np.isfinite(timeout) or timeout <= 0:
        raise ValueError("jobs and timeout must be positive")
    if score_decimals is not None and not 0 <= score_decimals <= 10:
        raise ValueError("score-decimals must be in 0..10")
    binary = shutil.which(tmalign)
    if binary is None:
        raise ValueError(f"Cannot find TM-align executable: {tmalign}")
    files, names = discover(input_dir)
    if len(files) < 2:
        raise ValueError("Need at least two retained structures for pairwise alignment")
    output = Path(output).resolve()
    total = len(files) * (len(files) - 1) // 2
    with recorded_run(output, "02_pairwise_tmalign", input=str(Path(input_dir).resolve()),
                      tmalign=binary, tmalign_sha256=sha256(binary), jobs=jobs, timeout=timeout,
                      score_decimals=score_decimals, save_alignments=save_alignments) as metadata:
        metadata.update(protein_count=len(files), expected_pairs=total, completed_pairs=0)
        with (output / "structures.tsv").open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["protein_id", "filename", "sha256", "source_path"])
            for name, path in zip(names, files):
                writer.writerow([name, path.name, sha256(path), str(path)])
        matrix = np.eye(len(files))
        logs = output / "alignments" if save_alignments else None
        if logs is not None:
            logs.mkdir()
        with (output / "pair_scores.tsv").open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["protein1", "protein2", "TM1", "TM2", "TM_avg", "matrix_score"])
            runner = lambda pair: align_pair(binary, files, pair, timeout, logs)
            for i, j, tm1, tm2 in bounded_results(runner, itertools.combinations(range(len(files)), 2), jobs):
                mean = (tm1 + tm2) / 2
                score = mean if score_decimals is None else float(f"{mean:.{score_decimals}f}")
                matrix[i, j] = matrix[j, i] = score
                writer.writerow([names[i], names[j], tm1, tm2, f"{mean:.10f}", score])
                metadata["completed_pairs"] += 1
                done = metadata["completed_pairs"]
                if done % 50 == 0 or done == total:
                    print(f"02: completed {done}/{total} unique pairs", flush=True)
        if metadata["completed_pairs"] != total:
            raise RuntimeError("Pair count is incomplete")
        pd.DataFrame(matrix, index=names, columns=names).to_csv(output / "tm_score_matrix.csv")
    return output / "tm_score_matrix.csv"


def read_matrix(path):
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    frame = frame.set_index(frame.columns[0])
    if (len(frame) < 2 or not frame.index.is_unique or not frame.columns.is_unique
            or list(frame.index) != list(frame.columns) or "" in frame.index):
        raise ValueError("Need a square matrix with matching, unique, nonempty row/column IDs")
    matrix = frame.to_numpy(dtype=float)
    if not np.isfinite(matrix).all() or not np.array_equal(matrix, matrix.T):
        raise ValueError("Matrix must be finite and symmetric")
    return matrix, frame.index.tolist()


def normalize(matrix):
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or len(matrix) < 2:
        raise ValueError("Need a square matrix with at least two proteins")
    if not np.isfinite(matrix).all() or not np.array_equal(matrix, matrix.T):
        raise ValueError("Similarity matrix must be finite and symmetric")
    if not np.all(np.diag(matrix) == 1) or np.any((matrix < 0) | (matrix > 1)):
        raise ValueError("Raw similarities must be in [0, 1], with diagonal 1")
    off_diagonal = matrix[~np.eye(len(matrix), dtype=bool)]
    minimum, maximum = float(off_diagonal.min()), float(off_diagonal.max())
    if maximum == minimum:
        raise ValueError("Min-max normalization is undefined: all pair scores are equal")
    return (matrix - minimum) / (maximum - minimum), minimum, maximum


def normalize_tm(input_file, output):
    matrix, names = read_matrix(input_file)
    normalized, minimum, maximum = normalize(matrix)
    output = Path(output).resolve()
    with recorded_run(output, "03_normalize_tm", input=str(Path(input_file).resolve()),
                      input_sha256=sha256(input_file)) as metadata:
        pd.DataFrame(normalized, index=names, columns=names).to_csv(output / "fulltm_norm.csv")
        metadata.update(off_diagonal_min=minimum, off_diagonal_max=maximum,
                        diagonal="Historical transform retained; distance diagonal is set to zero in stage 04")
    print(f"03: normalized using dataset minimum {minimum} and maximum {maximum}", flush=True)
    return output / "fulltm_norm.csv"


def upgma(input_file, output):
    normalized, names = read_matrix(input_file)
    distances = 1 - normalized
    np.fill_diagonal(distances, 0)
    if np.any(distances < 0) or np.any(distances > 1):
        raise ValueError("Off-diagonal normalized similarities must be in [0, 1]")
    hierarchy = linkage(squareform(distances, checks=True), method="average")
    output = Path(output).resolve()
    with recorded_run(output, "04_upgma", input=str(Path(input_file).resolve()),
                      input_sha256=sha256(input_file), method="average") as metadata:
        pd.DataFrame(distances, index=names, columns=names).to_csv(output / "distance_matrix.csv")
        pd.DataFrame(hierarchy, columns=["Cluster1", "Cluster2", "Distance", "NumMembers"]).to_csv(
            output / "upgma_linkage.csv", index=False)
        pd.DataFrame({"leaf_id": range(len(names)), "protein_id": names}).to_csv(
            output / "tree_labels.tsv", sep="\t", index=False)
        metadata["protein_count"] = len(names)
    print(f"04: computed {len(hierarchy)} UPGMA merges", flush=True)
    return output / "upgma_linkage.csv", output / "tree_labels.tsv"


def newick(hierarchy, names, height_scale=0.5):
    root = to_tree(hierarchy)
    stack = [(root, root.dist, False)]
    pieces = []
    while stack:
        node, parent_distance, closing = stack.pop()
        length = (parent_distance - node.dist) * height_scale
        if closing:
            pieces.append(f"):{length:.5f}")
        elif node.is_leaf():
            label = "'" + str(names[node.id]).replace("'", "''") + "'"
            pieces.append(f"{label}:{length:.5f}")
        else:
            pieces.append("(")
            stack.append((node, parent_distance, True))
            stack.append((node.right, node.dist, False))
            stack.append((None, 0, False))
            stack.append((node.left, node.dist, False))
        while stack and stack[-1][0] is None:
            stack.pop()
            pieces.append(",")
    return "".join(pieces) + ";\n"


def export_newick(linkage_file, labels_file, output, legacy_lengths=False):
    frame = pd.read_csv(linkage_file)
    if frame.columns.tolist() != ["Cluster1", "Cluster2", "Distance", "NumMembers"]:
        raise ValueError("Unexpected linkage columns")
    hierarchy = frame.to_numpy(dtype=float)
    is_valid_linkage(hierarchy, throw=True)
    labels = pd.read_csv(labels_file, sep="\t", dtype=str, keep_default_na=False)
    if (labels.columns.tolist() != ["leaf_id", "protein_id"]
            or labels["leaf_id"].tolist() != [str(i) for i in range(len(hierarchy) + 1)]
            or not labels["protein_id"].is_unique or "" in labels["protein_id"].tolist()):
        raise ValueError("Tree labels must uniquely identify every leaf in linkage order")
    names = labels["protein_id"].tolist()
    output = Path(output).resolve()
    with recorded_run(output, "05_export_newick", linkage=str(Path(linkage_file).resolve()),
                      linkage_sha256=sha256(linkage_file), labels_sha256=sha256(labels_file),
                      legacy_lengths=legacy_lengths, node_height="linkage distance / 2"):
        (output / "tree.newick").write_text(newick(hierarchy, names))
        if legacy_lengths:
            (output / "tree_legacy_lengths.newick").write_text(newick(hierarchy, names, 1))
    print(f"05: saved {len(names)}-protein tree to {output / 'tree.newick'}", flush=True)
    return output / "tree.newick"


def stage_main(stage):
    descriptions = {1: "Filter AlphaFold3 CIFs by mean atom pLDDT >= 70",
                    2: "Calculate and mirror pairwise TM-align scores",
                    3: "Min-max normalize the raw TM-score matrix",
                    4: "Cluster normalized distances with UPGMA",
                    5: "Export the saved UPGMA linkage as Newick"}
    defaults = {1: DATA, 2: RESULTS / "01_filtered/cif",
                3: RESULTS / "02_pairwise/tm_score_matrix.csv",
                4: RESULTS / "03_normalized/fulltm_norm.csv",
                5: RESULTS / "04_upgma/upgma_linkage.csv"}
    outputs = {1: "01_filtered", 2: "02_pairwise", 3: "03_normalized", 4: "04_upgma", 5: "05_tree"}
    parser = argparse.ArgumentParser(description=descriptions[stage])
    parser.add_argument("--input", type=Path, default=defaults[stage])
    parser.add_argument("--output", type=Path, default=RESULTS / outputs[stage])
    if stage == 1:
        parser.add_argument("--threshold", type=float, default=70)
    if stage == 2:
        add_alignment_options(parser)
    if stage == 5:
        parser.add_argument("--labels", type=Path, default=RESULTS / "04_upgma/tree_labels.tsv")
        parser.add_argument("--legacy-lengths", action="store_true")
    args = parser.parse_args()
    try:
        if stage == 1:
            filter_plddt(args.input, args.output, args.threshold)
        elif stage == 2:
            pairwise_tmalign(args.input, args.output, args.tmalign, args.jobs, args.timeout,
                             args.score_decimals, args.save_alignments)
        elif stage == 3:
            normalize_tm(args.input, args.output)
        elif stage == 4:
            upgma(args.input, args.output)
        else:
            export_newick(args.input, args.labels, args.output, args.legacy_lengths)
    except (ValueError, RuntimeError, OSError) as error:
        parser.exit(1, f"ERROR: {error}\n")


def add_alignment_options(parser):
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--tmalign", default="TMalign")
    parser.add_argument("--timeout", type=float, default=600)
    parser.add_argument("--score-decimals", type=int, default=None,
                        help="Default: unrounded average; use 3 for historical shell-script precision")
    parser.add_argument("--save-alignments", action="store_true")


def pipeline_main():
    parser = argparse.ArgumentParser(description="AlphaFold3 CIFs -> pLDDT filter -> TM-align -> UPGMA tree")
    parser.add_argument("--version", action="version", version=VERSION)
    parser.add_argument("--input", type=Path, default=DATA)
    parser.add_argument("--output", type=Path, default=RESULTS)
    parser.add_argument("--threshold", type=float, default=70)
    parser.add_argument("--skip-filter", action="store_true", help="Use only with already selected CIFs")
    parser.add_argument("--raw-only", action="store_true", help="Stop after pairwise TM-scores")
    parser.add_argument("--legacy-lengths", action="store_true")
    add_alignment_options(parser)
    args = parser.parse_args()
    output = args.output.resolve()
    try:
        with recorded_run(output, "pipeline", input=str(args.input.resolve()), threshold=args.threshold,
                          skip_filter=args.skip_filter, raw_only=args.raw_only, jobs=args.jobs,
                          score_decimals=args.score_decimals) as metadata:
            inputs = args.input if args.skip_filter else filter_plddt(args.input, output / "01_filtered", args.threshold)
            matrix = pairwise_tmalign(inputs, output / "02_pairwise", args.tmalign, args.jobs,
                                      args.timeout, args.score_decimals, args.save_alignments)
            metadata["raw_matrix"] = str(matrix)
            if not args.raw_only:
                normalized = normalize_tm(matrix, output / "03_normalized")
                hierarchy, labels = upgma(normalized, output / "04_upgma")
                metadata["tree"] = str(export_newick(hierarchy, labels, output / "05_tree", args.legacy_lengths))
    except (ValueError, RuntimeError, OSError) as error:
        parser.exit(1, f"ERROR: {error}\n")
