#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
独立脚本：为 nps_physi_chem_properties 表中 morgan_fp_binary 为空的天然产物
生成 Morgan/ECFP6 指纹并回写到 MySQL 数据库。

默认连接项目当前数据库配置：npbioactivitydbtest / root / 1234 / localhost:3306

运行示例：
    python backfill_morgan_fingerprints.py
    python backfill_morgan_fingerprints.py --batch-size 500
    python backfill_morgan_fingerprints.py --force

依赖：
    pip install mysqlclient rdkit-pypi
"""

from __future__ import annotations

import argparse
import sys
from typing import Iterable, List, Optional, Sequence, Tuple

try:
    import MySQLdb  # mysqlclient
except ImportError as exc:  # pragma: no cover
    raise SystemExit(
        "缺少 mysqlclient 依赖。请先安装：pip install mysqlclient"
    ) from exc

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    try:
        from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
    except ImportError:
        GetMorganGenerator = None
except ImportError as exc:  # pragma: no cover
    raise SystemExit(
        "缺少 RDKit 依赖。请先安装：pip install rdkit-pypi"
    ) from exc


DB_CONFIG = {
    "host": "localhost",
    "port": 3306,
    "user": "root",
    "password": "1234",
    "database": "npbioactivitydbtest",
    "charset": "utf8mb4",
}

TABLE_NAME = "nps_physi_chem_properties"
BINARY_COLUMN = "morgan_fp_binary"
SMILES_COLUMN = "canonical_smiles"
ID_COLUMN = "NP_Id"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="回填 nps_physi_chem_properties 表中的 Morgan 指纹"
    )
    parser.add_argument("--batch-size", type=int, default=1000, help="每批处理记录数")
    parser.add_argument("--force", action="store_true", help="强制重算所有记录")
    parser.add_argument("--min-np-id", type=str, default=None, help="只处理 NP_Id 大于该值的记录")
    return parser.parse_args()


def connect_db():
    return MySQLdb.connect(
        host=DB_CONFIG["host"],
        port=DB_CONFIG["port"],
        user=DB_CONFIG["user"],
        passwd=DB_CONFIG["password"],
        db=DB_CONFIG["database"],
        charset=DB_CONFIG["charset"],
        use_unicode=True,
    )


def compute_fingerprint(smiles: str) -> Optional[bytes]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None

    if GetMorganGenerator is not None:
        gen = GetMorganGenerator(radius=3, fpSize=2048)
        fp = gen.GetFingerprint(mol)
    else:
        fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=3, nBits=2048)

    return fp.ToBinary()


def fetch_batch(cursor, force: bool, min_np_id: Optional[str], batch_size: int, offset: int):
    where_clauses = []
    params: List[object] = []

    if not force:
        where_clauses.append(f"{BINARY_COLUMN} IS NULL")

    where_clauses.append(f"{SMILES_COLUMN} IS NOT NULL")
    where_clauses.append(f"TRIM({SMILES_COLUMN}) <> ''")

    if min_np_id:
        where_clauses.append(f"{ID_COLUMN} > %s")
        params.append(min_np_id)

    where_sql = " AND ".join(where_clauses)
    sql = (
        f"SELECT {ID_COLUMN}, {SMILES_COLUMN} "
        f"FROM {TABLE_NAME} "
        f"WHERE {where_sql} "
        f"ORDER BY {ID_COLUMN} "
        f"LIMIT %s OFFSET %s"
    )
    params.extend([batch_size, offset])
    cursor.execute(sql, params)
    return cursor.fetchall()


def update_batch(cursor, updates: Sequence[Tuple[bytes, str]]):
    sql = f"UPDATE {TABLE_NAME} SET {BINARY_COLUMN} = %s WHERE {ID_COLUMN} = %s"
    cursor.executemany(sql, updates)


def main() -> int:
    args = parse_args()

    conn = connect_db()
    try:
        with conn.cursor() as cursor:
            count_where = []
            count_params: List[object] = []
            if not args.force:
                count_where.append(f"{BINARY_COLUMN} IS NULL")
            count_where.append(f"{SMILES_COLUMN} IS NOT NULL")
            count_where.append(f"TRIM({SMILES_COLUMN}) <> ''")
            if args.min_np_id:
                count_where.append(f"{ID_COLUMN} > %s")
                count_params.append(args.min_np_id)

            count_sql = f"SELECT COUNT(*) FROM {TABLE_NAME} WHERE {' AND '.join(count_where)}"
            cursor.execute(count_sql, count_params)
            total = int(cursor.fetchone()[0])

        if total == 0:
            print("没有需要处理的记录。")
            return 0

        print(f"待处理记录数: {total}")
        processed = 0
        success = 0
        failed = 0
        offset = 0

        while True:
            with conn.cursor() as cursor:
                rows = fetch_batch(cursor, args.force, args.min_np_id, args.batch_size, offset)

            if not rows:
                break

            updates: List[Tuple[bytes, str]] = []
            batch_success = 0
            batch_failed = 0

            for np_id, smiles in rows:
                processed += 1
                smiles = (smiles or "").strip()
                if not smiles:
                    failed += 1
                    batch_failed += 1
                    continue

                try:
                    fp_binary = compute_fingerprint(smiles)
                    if fp_binary is None:
                        failed += 1
                        batch_failed += 1
                        print(f"[WARN] 解析失败: {np_id}")
                        continue
                    updates.append((fp_binary, np_id))
                    success += 1
                    batch_success += 1
                except Exception as exc:
                    failed += 1
                    batch_failed += 1
                    print(f"[WARN] 处理失败 {np_id}: {exc}")

            if updates:
                with conn.cursor() as cursor:
                    update_batch(cursor, updates)
                conn.commit()

            progress = processed / total * 100
            print(
                f"进度: {processed}/{total} ({progress:.1f}%) - "
                f"成功: {success}, 失败: {failed} (本批 +{batch_success}/-{batch_failed})"
            )

            offset += args.batch_size

        print("\n指纹回填完成")
        print(f"总处理: {processed}")
        print(f"成功: {success}")
        print(f"失败: {failed}")
        return 0
    finally:
        conn.close()


if __name__ == "__main__":
    sys.exit(main())
