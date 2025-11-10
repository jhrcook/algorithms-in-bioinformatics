#! /usr/bin/env python3

from dataclasses import dataclass, field
from enum import Enum
from typing import Annotated, Final

from loguru import logger
from rich import print as rprint
from typer import Argument, Option, Typer

app = Typer(add_completion=False)


class Op(Enum):
    """Alignment operation."""

    Match = "Match"
    Mismatch = "Mismatch"
    Insertion = "Insertion"
    Deletion = "Deletion"


@dataclass
class Alignment:
    """Alignmet result class."""

    score: int = 0
    ops: list[Op] = field(default_factory=lambda: [])

    def copy(self) -> Alignment:
        return Alignment(self.score, self.ops[:])

    def update(self, cost: int, op: Op) -> Alignment:
        _new_align = self.copy()
        _new_align.score += cost
        _new_align.ops.append(op)
        return _new_align

    def describe(self, a: str, b: str) -> None:
        print(f"Alignment score: {self.score}")
        a_line, b_line = "[bold]A:[/bold] ", "[bold]B:[/bold] "
        i, j = 0, 0
        _insert = "[red]-[/red]"
        for op in self.ops:
            if op is Op.Match:
                a_line += a[i]
                i += 1
                b_line += b[j]
                j += 1
            elif op is Op.Mismatch:
                a_line += f"[cyan]{a[i]}[/cyan]"
                i += 1
                b_line += f"[cyan]{b[j]}[/cyan]"
                j += 1
            elif op is Op.Deletion:
                a_line += a[i]
                i += 1
                b_line += _insert
            elif op is Op.Insertion:
                a_line += _insert
                b_line += b[j]
                j += 1
        rprint(a_line)
        rprint(b_line)


class NeedlemanWunschGlobalAlignment:
    """Needleman-Wunsch algorithm for global alignment."""

    def __init__(
        self,
        a: str,
        b: str,
        match_cost: int = 2,
        mismatch_cost: int = -1,
        deletion_cost: int = -2,
        insertion_cost: int = -2,
    ) -> None:
        self.a = a
        self.b = b
        self._alignment_grid: dict[tuple[int, int], Alignment] = {}
        self.score_func: dict[Op, int] = {
            Op.Match: match_cost,
            Op.Mismatch: mismatch_cost,
            Op.Deletion: deletion_cost,
            Op.Insertion: insertion_cost,
        }

    def V(self, i: int, j: int, prev_align: Alignment) -> Alignment:
        # Memoized.
        if memo_align := self._alignment_grid.get((i, j)):
            return memo_align

        new_align: Alignment
        if i == -1 and j == -1:
            new_align = prev_align
        elif i == -1:
            new_align = self.V(i, j - 1, prev_align).update(
                self.score_func[Op.Insertion], Op.Insertion
            )

        elif j == -1:
            new_align = self.V(i - 1, j, prev_align).update(
                self.score_func[Op.Insertion], Op.Insertion
            )
        else:
            # match
            op = Op.Match if self.a[i] == self.b[j] else Op.Mismatch
            ma = self.V(i - 1, j - 1, prev_align).update(self.score_func[op], op)
            # deletion
            dela = self.V(i - 1, j, prev_align).update(
                self.score_func[Op.Deletion], Op.Deletion
            )
            # insertion
            insa = self.V(i, j - 1, prev_align).update(
                self.score_func[Op.Insertion], Op.Insertion
            )
            new_align = max(ma, dela, insa, key=lambda a: a.score)

        self._alignment_grid[(i, j)] = new_align
        return new_align

    def align_sequences(self) -> Alignment:
        self._alignment_grid = {}
        self.V(len(self.a) - 1, len(self.b) - 1, Alignment())
        return self._alignment_grid[len(self.a) - 1, len(self.b) - 1]


@dataclass
class LocalAlignment:
    """Local alignment."""

    x: str = ""
    y: str = ""
    score: int = 0
    ops: list[Op] = field(default_factory=lambda: [])

    def copy(self) -> LocalAlignment:
        return LocalAlignment(self.x, self.y, self.score, self.ops[:])

    def update(self, a_i: str, b_j: str, cost: int, op: Op) -> LocalAlignment:
        _new_align = self.copy()

        if op in {Op.Match, Op.Mismatch}:
            _new_align.x += a_i
            _new_align.y += b_j
        elif op is Op.Deletion:
            _new_align.x += a_i
            _new_align.y += "-"
        elif op is Op.Insertion:
            _new_align.x += "-"
            _new_align.y += b_j

        _new_align.score += cost
        _new_align.ops.append(op)
        return _new_align

    def describe(self) -> None:
        print(f"Alignment score: {self.score}")
        rprint(f"[bold]A:[/bold] {self.x}")
        rprint(f"[bold]B:[/bold] {self.y}")


class SmithWatermanLocalAlignment:
    """Smith-Waterman local alignment."""

    def __init__(
        self,
        a: str,
        b: str,
        match_cost: int = 2,
        mismatch_cost: int = -1,
        deletion_cost: int = -2,
        insertion_cost: int = -2,
    ) -> None:
        self.a = a
        self.b = b
        self._alignment_grid: dict[tuple[int, int], LocalAlignment] = {}
        self.score_func: Final[dict[Op, int]] = {
            Op.Match: match_cost,
            Op.Mismatch: mismatch_cost,
            Op.Deletion: deletion_cost,
            Op.Insertion: insertion_cost,
        }

    def V(self, i: int, j: int, prev_align: LocalAlignment) -> LocalAlignment:
        # Memoized.
        if memo_align := self._alignment_grid.get((i, j)):
            return memo_align

        new_align: LocalAlignment
        if i == -1 or j == -1:
            new_align = prev_align
        else:
            # match
            op = Op.Match if self.a[i] == self.b[j] else Op.Mismatch
            ma = self.V(i - 1, j - 1, prev_align).update(
                self.a[i], self.b[j], self.score_func[op], op
            )
            # deletion
            dela = self.V(i - 1, j, prev_align).update(
                self.a[i], self.b[j], self.score_func[Op.Deletion], Op.Deletion
            )
            # insertion
            insa = self.V(i, j - 1, prev_align).update(
                self.a[i], self.b[j], self.score_func[Op.Insertion], Op.Insertion
            )
            new_align = max(prev_align, ma, dela, insa, key=lambda a: a.score)

        self._alignment_grid[(i, j)] = new_align
        return new_align

    def align_sequences(self) -> tuple[tuple[int, int], LocalAlignment]:
        self._alignment_grid = {}
        self.V(len(self.a) - 1, len(self.b) - 1, LocalAlignment())
        self._alignment_grid.pop((0, 0))
        return max(self._alignment_grid.items(), key=lambda t: t[1].score)


@app.command()
def global_alignment(
    seq_a: Annotated[str, Argument(help="String A.")],
    seq_b: Annotated[str, Argument(help="String B.")],
    match: Annotated[int, Option("-m", "--match", help="Cost for a match.")] = 2,
    mismatch: Annotated[
        int, Option("-x", "--mismatch", help="Cost for a mismatch.")
    ] = -1,
    deletion: Annotated[
        int, Option("-d", "--deletion", help="Cost for a deletion.")
    ] = -2,
    insertion: Annotated[
        int, Option("-i", "--insertion", help="Cost for a insertion.")
    ] = -2,
) -> None:
    """Global Alignment of sequences A and B"""
    nwga = NeedlemanWunschGlobalAlignment(
        seq_a,
        seq_b,
        match_cost=match,
        mismatch_cost=mismatch,
        deletion_cost=deletion,
        insertion_cost=insertion,
    )
    logger.info("Executing alignment...")
    ga = nwga.align_sequences()
    logger.info("Done!")
    ga.describe(seq_a, seq_b)


@app.command()
def local_alignment(
    seq_a: Annotated[str, Argument(help="String A.")],
    seq_b: Annotated[str, Argument(help="String B.")],
    match: Annotated[int, Option("-m", "--match", help="Cost for a match.")] = 2,
    mismatch: Annotated[
        int, Option("-x", "--mismatch", help="Cost for a mismatch.")
    ] = -1,
    deletion: Annotated[
        int, Option("-d", "--deletion", help="Cost for a deletion.")
    ] = -2,
    insertion: Annotated[
        int, Option("-i", "--insertion", help="Cost for a insertion.")
    ] = -2,
) -> None:
    """Global Alignment of sequences A and B"""
    swla = SmithWatermanLocalAlignment(
        seq_a,
        seq_b,
        match_cost=match,
        mismatch_cost=mismatch,
        deletion_cost=deletion,
        insertion_cost=insertion,
    )
    logger.info("Executing alignment...")
    locs, la = swla.align_sequences()
    logger.info("Done!")
    logger.info(f"Locations: {locs}")
    la.describe()
    # rprint(la.ops)


if __name__ == "__main__":
    app()
