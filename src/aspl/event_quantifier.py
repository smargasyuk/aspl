from typing import Protocol
from dataclasses import dataclass
import polars as pl
from .events_generic import RawEvent, get_junctions_from_path
from .formatters import UnderscoreSeparated

ufmt = UnderscoreSeparated()


class JunctionDatasetConnector(Protocol):

    def get_junctions_counts(self, junction_ids: list[str]) -> pl.DataFrame: ...


JUNCTION_COUNTS_COLUMNS = ("junction_id", "fname", "total_count")


def validate_junction_counts_schema(df: pl.DataFrame) -> None:
    missing = set(JUNCTION_COUNTS_COLUMNS) - set(df.columns)
    if missing:
        raise ValueError(
            f"Junction counts table is missing required columns: {sorted(missing)}; "
            f"expected at least {list(JUNCTION_COUNTS_COLUMNS)}"
        )


@dataclass(frozen=True)
class TableJunctionConnector:
    """JunctionDatasetConnector backed by an in-memory polars table with columns: junction_id, fname, total_count."""

    table: pl.DataFrame

    def __post_init__(self):
        validate_junction_counts_schema(self.table)

    def get_junctions_counts(self, junction_ids: list[str]) -> pl.DataFrame:
        return self.table.filter(pl.col("junction_id").is_in(junction_ids))


def get_junction_lists(event: RawEvent):
    result = []
    for path in event.paths:
        result.append(
            [ufmt.format(junction) for junction in get_junctions_from_path(path)]
        )
    return result


def get_junction_table(event: RawEvent) -> pl.DataFrame:
    result = []
    for path_idx, path in enumerate(event.paths):
        for junction in get_junctions_from_path(path):
            result.append({"path_idx": path_idx, "junction_id": ufmt.format(junction)})
    return pl.DataFrame(result)


def pad_list_column(
    df: pl.DataFrame, col: str, pad_value, pad_length: int
) -> pl.DataFrame:
    return df.with_columns(
        pl.lit(pad_value)
        .repeat_by(pad_length - pl.col(col).list.len())
        .list.concat(col)
        .alias(col)
    )


def calculate_psi_per_fname(
    junction_counts: pl.DataFrame,
    path_lenghts: list[int],
    target_isoform_idx: int = 1,
    jxn_agg_func=None,
):
    if jxn_agg_func is None:
        jxn_agg_func = lambda e: e.list.min()

    counts_by_paths = junction_counts.group_by(["fname", "path_idx"]).agg(
        pl.col("total_count")
    )

    counts_by_paths_padded = pl.concat(
        [
            pad_list_column(
                counts_by_paths.filter(pl.col("path_idx") == i),
                "total_count",
                0,
                path_len,
            )
            for i, path_len in enumerate(path_lenghts)
        ]
    )

    isoform_ratios = (
        counts_by_paths_padded.with_columns(jxn_agg_func(pl.col("total_count")))
        .pivot(values="total_count", on="path_idx", index=["fname"])
        .fill_null(0)
        .with_columns(EXP=pl.sum_horizontal(str(i) for i in range(len(path_lenghts))))
        .with_columns((pl.col(str(target_isoform_idx)) / pl.col("EXP")).alias("PSI"))
    )

    return isoform_ratios


def get_isoform_fraction(
    event: RawEvent,
    j_connector: JunctionDatasetConnector,
    target_isoform_idx: int | None = None,
    jxn_agg_func=None,
) -> pl.DataFrame:
    if target_isoform_idx is None:
        # TODO: choose the isoform of interest here
        target_isoform_idx = 1

    path_junction_lists = get_junction_lists(event)
    path_junction_table = pl.DataFrame(
        [
            {"path_idx": path_idx, "junction_id": junction_id}
            for path_idx, path in enumerate(path_junction_lists)
            for junction_id in path
        ]
    )
    path_lenghts = [len(p) for p in path_junction_lists]

    dfj1 = j_connector.get_junctions_counts(
        path_junction_table["junction_id"].to_list()
    )
    dfj2 = path_junction_table.join(dfj1, on="junction_id")

    dfj3 = calculate_psi_per_fname(
        dfj2,
        path_lenghts,
        target_isoform_idx=target_isoform_idx,
        jxn_agg_func=jxn_agg_func,
    )
    return dfj3
