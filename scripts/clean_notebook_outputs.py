#!/usr/bin/env python3
"""
clean_notebook_outputs.py
Git 커밋 전 Jupyter Notebook(.ipynb) 셀 출력이 과도하게 길어진 경우
상위 N줄만 남기거나(기본 30줄), --clear 옵션으로 전체 출력을 비워 파일 비대화를 방지합니다.

사용법:
  python3 scripts/clean_notebook_outputs.py                 # 30줄 초과 출력만 깔끔하게 축약
  python3 scripts/clean_notebook_outputs.py --max-lines 20  # 20줄 초과 출력 축약
  python3 scripts/clean_notebook_outputs.py --clear         # 모든 실행 출력 및 실행 번호 초기화
"""

import argparse
import json
from pathlib import Path


def clean_notebook(nb_path: Path, max_lines: int, clear_all: bool) -> bool:
    data = json.loads(nb_path.read_text(encoding="utf-8"))
    changed = False

    for cell in data.get("cells", []):
        if cell.get("cell_type") != "code":
            continue

        if clear_all:
            if cell.get("outputs") or cell.get("execution_count") is not None:
                cell["outputs"] = []
                cell["execution_count"] = None
                changed = True
            continue

        new_outputs = []
        for out in cell.get("outputs", []):
            if "text" in out and isinstance(out["text"], list):
                lines = out["text"]
                if len(lines) > max_lines:
                    omitted = len(lines) - max_lines
                    out["text"] = lines[:max_lines] + [
                        f"... [Git 경량화를 위해 나머지 {omitted}줄 생략됨] ...\n"
                    ]
                    changed = True
            new_outputs.append(out)
        cell["outputs"] = new_outputs

    if changed:
        nb_path.write_text(
            json.dumps(data, ensure_ascii=False, indent=1) + "\n",
            encoding="utf-8",
        )
    return changed


def main() -> None:
    parser = argparse.ArgumentParser(description="Jupyter Notebook 출력 경량화 도구")
    parser.add_argument("--max-lines", type=int, default=30, help="셀당 허용할 최대 출력 줄 수")
    parser.add_argument("--clear", action="store_true", help="모든 셀 출력 완전 초기화")
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parent.parent
    notebooks = sorted((repo_root / "notebooks").glob("*.ipynb"))

    for nb in notebooks:
        modified = clean_notebook(nb, args.max_lines, args.clear)
        status = "정리됨" if modified else "유지됨"
        print(f"[{status}] {nb.relative_to(repo_root)}")


if __name__ == "__main__":
    main()
