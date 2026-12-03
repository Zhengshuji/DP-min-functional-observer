"""让 examples 在“尚未安装包”的仓库副本里也能直接运行。

已安装时直接使用已安装的包；未安装时把仓库的 src/ 临时加入 sys.path。
只影响示例脚本，不改变库本身的导入行为。
"""

from __future__ import annotations

import sys
from pathlib import Path


def ensure_package() -> None:
    try:
        import functional_observer  # noqa: F401
        return
    except ModuleNotFoundError:
        src = Path(__file__).resolve().parents[1] / "src"
        if not src.is_dir():
            raise
        if str(src) not in sys.path:
            sys.path.insert(0, str(src))
