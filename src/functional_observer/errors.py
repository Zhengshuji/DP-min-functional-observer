"""公开异常类型。

`InvalidInputError` 是唯一对外承诺的输入异常：调用方可以用它区分
“输入不合法”（参数越界、模型不匹配、元素不是有理数等）与程序内部错误。
"""

from __future__ import annotations


class InvalidInputError(ValueError):
    """输入违反数学前提或 API 约定。"""
