"""Fast3 QTN 拟合日志、命中资格和报告用语。按 Fast3VmrMLM 3.0 校验。"""
import math
import re


NOTICES = {
    "HE_FALLBACK": (
        "空模型改用 HE 回归，HEseed 控制另一次有放回的材料对抽样。"
        "它会影响方差分量，全量标记校准无法消除这种敏感性。请复核去除 Fast3 后的区间和其他模型。"
    ),
    "RANK_INT": "Fast3 内部进行了秩逆正态变换。该模型效应以变换后的尺度表示，不能直接按表型原单位解读。",
    "H2_DEFAULTED": "HE 估计不可用，软件代入了 50% 遗传力。本模型的命中仅供诊断。",
    "GAMMA_FEW_MARKERS": "至少一类可用于全量校准的标记少于原抽样起点 200，需审查可估计标记数。",
    "GAMMA_CHR_SENSITIVE": "至少一类方差比对去除单条染色体敏感，详见全量校准表。该提示不改变 LOD 阈值。",
    "GAMMA_ITERATION_LIMIT": "方差比估计达到迭代上限，需复核仅由 Fast3 支持的信号。",
    "GAMMA_CV_NONFINITE": "方差比的变异系数出现非有限值，需结合最终方差比及其他模型复核。",
    "GAMMA_EXTREME": "最终方差比中有绝对值达到 10¹² 的有限分量。此为数值诊断，请核对去掉 Fast3 后的区间与分级。",
    "GAMMA_NONFINITE": "最终方差比出现非有限值。本模型的命中仅供诊断。",
}


def usable(notes):
    return not {"H2_DEFAULTED", "GAMMA_NONFINITE"}.intersection(notes)


def split_fit(text):
    """The native null fit also runs its own marker pilot. Its covariance fit stays in use."""
    lines = text.splitlines()
    tagged = ["FAST3_PILOT_BEGIN", "FAST3_PILOT_END", "FAST3_FULL_CALIBRATION"]
    if not any(t in lines for t in tagged):
        return "", text
    if not all(lines.count(t) == 1 for t in tagged):
        raise ValueError("Incomplete Fast3 full calibration log")
    start, end, full = (lines.index(t) for t in tagged)
    if not start < end < full < lines.index("FAST3_QTN_DONE"):
        raise ValueError("Fast3 calibration log out of order")
    return "\n".join(lines[start+1:end]), "\n".join(lines[full:])


def pilot_notes(log):
    if log is None:
        return []
    pilot, _ = split_fit(log.read_text(encoding="utf-8", errors="replace"))
    return ratio_notes(pilot)


def fit_notes(log):
    if log is None:
        return ["NOT_RECORDED"]
    text = log.read_text(encoding="utf-8", errors="replace")
    if text.splitlines().count("FAST3_QTN_DONE") != 1:
        raise ValueError("Incomplete Fast3 fit log")
    summary = " ".join(text.lower().split())
    notes = []
    if "use he regression to fit mlm" in summary or "he regression was used for fitting mlm" in summary:
        notes.append("HE_FALLBACK")
    # Fast3 3.0 spells this "nomalization". It can transform even when invNormalize is FALSE.
    if re.search(r"(?im)^\s*perform the inverse nor?malization for\s+", text):
        notes.append("RANK_INT")
    # An out-of-range HE estimate and a failed HE fit use different messages.
    # Estimating 0.5 from data is distinct from substituting it.
    if re.search(r"\b(?:reset the heritability|heritability was set) to be 50\s*%", summary):
        notes.append("H2_DEFAULTED")
    _, active = split_fit(text)
    notes.extend(ratio_notes(active))
    for line in active.splitlines():
        if line.startswith("FAST3_DIAGNOSTIC "):
            note = line.split(" ", 1)[1]
            if note not in NOTICES:
                raise ValueError(f"Unknown Fast3 diagnostic {note}")
            if note not in notes:
                notes.append(note)
    return notes


def ratio_notes(text):
    notes = []
    if "iterations finished reach to" in text.lower():
        notes.append("GAMMA_ITERATION_LIMIT")

    # A CV can be undefined even when all final ratios are finite.
    nonfinite = re.compile(r"\b(?:na|nan|inf|infinity)\b", re.I)
    lines = text.lower().splitlines()
    if any("final cv for grammar-gamma" in line and nonfinite.search(line) for line in lines):
        notes.append("GAMMA_CV_NONFINITE")
    if any("final grammar-gamma is" in line and nonfinite.search(line) for line in lines):
        notes.append("GAMMA_NONFINITE")
    # Diagnostic for the observed finite, very large ratios. It does not set a new LOD cutoff.
    for line in lines:
        if "final grammar-gamma is" in line:
            values = re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:e[-+]?\d+)?",
                                line.split("final grammar-gamma is", 1)[1])
            if any(math.isfinite(float(v)) and abs(float(v)) >= 1e12 for v in values):
                notes.append("GAMMA_EXTREME")
                break
    return notes
