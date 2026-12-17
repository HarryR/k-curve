"""Compare the old and reduced window schedules on note 243's saved group inputs."""
from __future__ import annotations

import csv
import sys
from argparse import ArgumentParser
from pathlib import Path
from typing import Iterator

if __package__:
    from .midpoint import plan
    from .reduction import reduce_box
else:
    if __name__ == "__main__":
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    from midpoint import plan
    from reduction import reduce_box
from windows import schedule


def rows(target: int | None = None) -> Iterator[dict[str, int | str]]:
    source = Path(__file__).resolve().parents[1]/"243_code"/"audit.csv"
    with source.open(newline="") as f:
        for row in csv.DictReader(f):
            lengths = tuple(map(int, row["lengths"].split("/")))
            mass = int(row["mass_bits"])
            old = schedule(lengths, int(row["precision"]), mass)
            base = int(row["dimension"])-old.added_dimension
            grid = plan(len(lengths), 16*(old.damping_nodes-1), mass)
            new = reduce_box(grid, old.radius if target is None else target)
            visits = int(row["nodes"])*int(row["frequencies"])
            lower, upper = new.calls(old.groups, old.damping_nodes)
            yield dict(p=row["p"], b=row["b"], term=row["term"], part=row["part"],
                       cap=row["cap"], intervals=len(lengths), base=base,
                       old_steps=old.steps, old_radius=old.radius,
                       old_dimension=int(row["dimension"]), old_lower=int(row["gaussian_lower"]),
                       old_upper=int(row["gaussian_upper"]), grid_length=grid.length,
                       grid_nodes=grid.nodes, box_bits=grid.box_bits, steps=len(new.steps),
                       radius=new.radius, dimension=base+new.added_dimension,
                       lower=visits*lower, upper=visits*upper)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--target", type=int, help="terminal radius target, default from note 243")
    records = rows(parser.parse_args().target)
    first = next(records)
    writer = csv.DictWriter(sys.stdout, fieldnames=list(first), lineterminator="\n")
    writer.writeheader()
    writer.writerow(first)
    writer.writerows(records)
