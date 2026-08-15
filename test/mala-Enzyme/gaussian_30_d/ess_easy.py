#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
交互式 MCMC ESS 计算程序

直接运行：
    python3 ess_easy.py

程序会依次询问：
1. 链文件名或完整路径
2. burn-in 丢弃行数
3. 参数列数
4. burn-in 后最多读取多少行
5. 运行时间（可选，用于计算 ESS/s）

默认文件结构：
    前 n_params 列：模型参数
    倒数第 2 列：迭代编号
    最后 1 列：累计接受次数
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import arviz as az
import numpy as np


def input_int(prompt: str, default: int, minimum: int = 0) -> int:
    while True:
        text = input(f"{prompt} [默认 {default}]: ").strip()
        if not text:
            return default
        try:
            value = int(text)
        except ValueError:
            print("请输入整数。")
            continue
        if value < minimum:
            print(f"数值不能小于 {minimum}。")
            continue
        return value


def input_optional_float(prompt: str) -> float | None:
    while True:
        text = input(f"{prompt} [直接回车跳过]: ").strip()
        if not text:
            return None
        try:
            value = float(text)
        except ValueError:
            print("请输入数字。")
            continue
        if value <= 0:
            print("数值必须大于 0。")
            continue
        return value


def first_numeric_row(path: Path) -> tuple[int, int]:
    """返回需要跳过的表头行数和数值数据列数。"""
    skipped = 0
    with path.open("r", encoding="utf-8", errors="replace") as file:
        for line in file:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                skipped += 1
                continue

            tokens = stripped.split()
            try:
                [float(token) for token in tokens]
            except ValueError:
                skipped += 1
                continue

            return skipped, len(tokens)

    raise ValueError("文件中没有找到数值数据。")


def normalize_column(index: int, n_columns: int) -> int:
    result = index if index >= 0 else n_columns + index
    if result < 0 or result >= n_columns:
        raise IndexError(
            f"列号 {index} 无效，文件只有 {n_columns} 列。"
        )
    return result


def load_selected_data(
    path: Path,
    n_params: int,
    burn: int,
    max_rows_after_burn: int | None,
    iteration_column: int,
    accepted_column: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    header_rows, n_columns = first_numeric_row(path)

    if n_params < 1:
        raise ValueError("参数列数必须大于 0。")
    if n_params > n_columns:
        raise ValueError(
            f"设置了 {n_params} 个参数列，但文件只有 {n_columns} 列。"
        )

    iter_col = normalize_column(iteration_column, n_columns)
    accept_col = normalize_column(accepted_column, n_columns)

    usecols = list(range(n_params)) + [iter_col, accept_col]
    max_rows_for_load = (
        None
        if max_rows_after_burn is None
        else burn + max_rows_after_burn
    )

    data = np.loadtxt(
        path,
        comments="#",
        skiprows=header_rows,
        usecols=usecols,
        dtype=np.float64,
        ndmin=2,
        max_rows=max_rows_for_load,
    )

    if burn >= data.shape[0]:
        raise ValueError(
            f"burn-in={burn}，但实际只读取到 {data.shape[0]} 行数据。"
        )

    data = data[burn:]
    parameters = data[:, :n_params]
    iterations = data[:, n_params]
    accepted = data[:, n_params + 1]

    finite = (
        np.all(np.isfinite(parameters), axis=1)
        & np.isfinite(iterations)
        & np.isfinite(accepted)
    )

    if not np.all(finite):
        removed = int(len(finite) - np.count_nonzero(finite))
        print(f"警告：删除了 {removed} 行 NaN 或无穷值数据。")
        parameters = parameters[finite]
        iterations = iterations[finite]
        accepted = accepted[finite]

    if len(parameters) < 20:
        raise ValueError(
            f"burn-in 后只剩 {len(parameters)} 行，无法可靠计算 ESS。"
        )

    return parameters, iterations, accepted, n_columns


def calculate_whole_chain_acceptance(
    path: Path,
    iteration_column: int,
    accepted_column: int,
) -> float | None:
    header_rows, n_columns = first_numeric_row(path)
    iter_col = normalize_column(iteration_column, n_columns)
    accept_col = normalize_column(accepted_column, n_columns)

    counters = np.loadtxt(
        path,
        comments="#",
        skiprows=header_rows,
        usecols=[iter_col, accept_col],
        dtype=np.float64,
        ndmin=2,
    )

    if len(counters) < 2:
        return None

    delta_iteration = counters[-1, 0] - counters[0, 0]
    delta_accepted = counters[-1, 1] - counters[0, 1]

    if delta_iteration <= 0:
        return None

    return float(delta_accepted / delta_iteration)


def calculate_ess(
    parameters: np.ndarray,
    names: list[str],
) -> tuple[np.ndarray, np.ndarray]:
    """
    分别计算每个参数的 bulk ESS 和 tail ESS。

    每个参数传给 ArviZ 的形状为：
        (链数, 抽样数) = (1, n_draws)

    tail ESS 显式使用 5% 和 95% 分位点，以兼容不同 ArviZ 版本。
    """
    bulk_values: list[float] = []
    tail_values: list[float] = []

    for index, _name in enumerate(names):
        chain_array = parameters[:, index][None, :]

        bulk_value = az.ess(
            chain_array,
            method="bulk",
        )
        tail_value = az.ess(
            chain_array,
            method="tail",
            prob=(0.05, 0.95),
        )

        bulk_values.append(
            float(np.asarray(bulk_value).squeeze())
        )
        tail_values.append(
            float(np.asarray(tail_value).squeeze())
        )

    return (
        np.asarray(bulk_values, dtype=float),
        np.asarray(tail_values, dtype=float),
    )


def save_csv(
    path: Path,
    names: list[str],
    bulk: np.ndarray,
    tail: np.ndarray,
    n_draws: int,
    runtime: float | None,
) -> None:
    fields = [
        "parameter",
        "bulk_ess",
        "tail_ess",
        "approx_tau_bulk",
    ]
    if runtime is not None:
        fields += [
            "bulk_ess_per_second",
            "tail_ess_per_second",
        ]

    with path.open("w", newline="", encoding="utf-8-sig") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()

        for name, bulk_value, tail_value in zip(names, bulk, tail):
            row = {
                "parameter": name,
                "bulk_ess": round(float(bulk_value), 3),
                "tail_ess": round(float(tail_value), 3),
                "approx_tau_bulk": round(
                    float(n_draws / bulk_value), 6
                ),
            }

            if runtime is not None:
                row["bulk_ess_per_second"] = round(
                    float(bulk_value / runtime), 3
                )
                row["tail_ess_per_second"] = round(
                    float(tail_value / runtime), 3
                )

            writer.writerow(row)


def interactive_settings() -> argparse.Namespace:
    print("=" * 66)
    print("MCMC ESS 计算程序")
    print("=" * 66)

    file_text = input(
        "请输入链文件名或完整路径 [默认 chain3.dat]: "
    ).strip()
    if not file_text:
        file_text = "./results082900/chain3.dat"

    burn = input_int(
        "请输入需要丢弃的 burn-in 行数",
        default=0,
        minimum=0,
    )
    n_params = input_int(
        "请输入参数列数",
        default=2,
        minimum=1,
    )
    max_rows_value = input_int(
        "burn-in 后最多读取多少行；输入 0 表示全部读取",
        default=0,
        minimum=0,
    )
    runtime = input_optional_float(
        "请输入运行时间（秒），用于计算 ESS/s"
    )

    return argparse.Namespace(
        file=Path(file_text),
        burn=burn,
        n_params=n_params,
        max_rows=(
            None if max_rows_value == 0 else max_rows_value
        ),
        runtime=runtime,
        iter_col=-2,
        accept_col=-1,
        output=None,
    )


def parse_args() -> argparse.Namespace:
    if len(sys.argv) == 1:
        return interactive_settings()

    parser = argparse.ArgumentParser(
        description="计算 MCMC 链的 bulk ESS、tail ESS 和 ESS/s。"
    )
    parser.add_argument("file", type=Path)
    parser.add_argument("--burn", type=int, default=0)
    parser.add_argument("--n-params", type=int, default=2)
    parser.add_argument(
        "--max-rows",
        type=int,
        default=0,
        help="burn-in 后最多读取的行数；0 表示全部",
    )
    parser.add_argument("--runtime", type=float, default=None)
    parser.add_argument("--iter-col", type=int, default=-2)
    parser.add_argument("--accept-col", type=int, default=-1)
    parser.add_argument("--output", type=Path, default=None)

    args = parser.parse_args()

    if args.burn < 0:
        parser.error("--burn 不能小于 0")
    if args.n_params < 1:
        parser.error("--n-params 必须大于 0")
    if args.max_rows < 0:
        parser.error("--max-rows 不能小于 0")
    if args.runtime is not None and args.runtime <= 0:
        parser.error("--runtime 必须大于 0")

    args.max_rows = None if args.max_rows == 0 else args.max_rows
    return args


def main() -> None:
    args = parse_args()

    if not args.file.is_file():
        raise FileNotFoundError(f"找不到文件：{args.file}")

    parameters, iterations, accepted, n_columns = load_selected_data(
        path=args.file,
        n_params=args.n_params,
        burn=args.burn,
        max_rows_after_burn=args.max_rows,
        iteration_column=args.iter_col,
        accepted_column=args.accept_col,
    )

    n_draws = len(parameters)
    names = [f"x{i}" for i in range(1, args.n_params + 1)]
    bulk, tail = calculate_ess(parameters, names)

    whole_acceptance = calculate_whole_chain_acceptance(
        path=args.file,
        iteration_column=args.iter_col,
        accepted_column=args.accept_col,
    )

    delta_iteration = iterations[-1] - iterations[0]
    delta_accepted = accepted[-1] - accepted[0]
    post_acceptance = (
        float(delta_accepted / delta_iteration)
        if delta_iteration > 0
        else None
    )

    output_path = (
        args.output
        if args.output is not None
        else args.file.with_name(f"{args.file.stem}_ess.csv")
    )

    save_csv(
        path=output_path,
        names=names,
        bulk=bulk,
        tail=tail,
        n_draws=n_draws,
        runtime=args.runtime,
    )

    print()
    print("=" * 86)
    print("基本信息")
    print("=" * 86)
    print(f"链文件                     : {args.file}")
    print(f"检测到的总列数             : {n_columns}")
    print(f"参数列数                   : {args.n_params}")
    print(f"丢弃的 burn-in 行数        : {args.burn}")
    print(f"用于计算 ESS 的样本数      : {n_draws}")

    if whole_acceptance is None:
        print("整条链接受率               : 无法计算")
    else:
        print(
            f"整条链接受率               : "
            f"{whole_acceptance * 100:.6f}%"
        )

    if post_acceptance is None:
        print("burn-in 后接受率            : 无法计算")
    else:
        print(
            f"burn-in 后接受率            : "
            f"{post_acceptance * 100:.6f}%"
        )

    print()
    print("=" * 86)
    print("各参数结果")
    print("=" * 86)

    if args.runtime is None:
        print(
            f"{'参数':<10}"
            f"{'Bulk ESS':>16}"
            f"{'Tail ESS':>16}"
            f"{'近似 tau':>16}"
        )
    else:
        print(
            f"{'参数':<10}"
            f"{'Bulk ESS':>16}"
            f"{'Tail ESS':>16}"
            f"{'近似 tau':>16}"
            f"{'Bulk ESS/s':>16}"
        )

    for name, bulk_value, tail_value in zip(names, bulk, tail):
        tau = n_draws / bulk_value

        if args.runtime is None:
            print(
                f"{name:<10}"
                f"{bulk_value:>16.3f}"
                f"{tail_value:>16.3f}"
                f"{tau:>16.6f}"
            )
        else:
            print(
                f"{name:<10}"
                f"{bulk_value:>16.3f}"
                f"{tail_value:>16.3f}"
                f"{tau:>16.6f}"
                f"{bulk_value / args.runtime:>16.3f}"
            )

    print()
    print("=" * 86)
    print("汇总")
    print("=" * 86)
    print(f"Minimum bulk ESS           : {np.min(bulk):.3f}")
    print(f"Median bulk ESS            : {np.median(bulk):.3f}")
    print(f"Maximum bulk ESS           : {np.max(bulk):.3f}")
    print(f"Minimum tail ESS           : {np.min(tail):.3f}")
    print(f"Median tail ESS            : {np.median(tail):.3f}")

    if args.runtime is not None:
        print(f"运行时间                   : {args.runtime:.6f} s")
        print(
            f"Minimum bulk ESS/s         : "
            f"{np.min(bulk) / args.runtime:.3f}"
        )
        print(
            f"Median bulk ESS/s          : "
            f"{np.median(bulk) / args.runtime:.3f}"
        )

    print(f"CSV 结果文件               : {output_path}")
    print("=" * 86)


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\n已取消。")
        sys.exit(130)
    except Exception as error:
        print(f"\n运行失败：{error}", file=sys.stderr)
        sys.exit(1)
