"""公开异常类型。"""

from __future__ import annotations


class InvalidInputError(ValueError):
    """输入违反数学前提或 API 约定。"""


class UnsupportedInputError(ValueError):
    """已弃用：仅为向后兼容保留。

    Kronecker 约化的可观测空间条件是*必要*条件（见 ALGORITHMS.md），
    因此求解器现在把这类输入判为不可行，而不是“不支持”。保留该类只是
    让捕获它的旧代码继续工作。
    """
