"""Fast3 QTN 拟合日志、命中资格和报告用语。按 Fast3VmrMLM 3.0 校验。"""
import math
import re


NOTICES = {
    "HE_FALLBACK": "软件用 HE 回归拟合混合模型，需结合方差估计和其他模型复核。",
    "H2_DEFAULTED": "HE 估计不可用，软件代入了 50% 遗传力。本模型的命中仅供诊断。",
    "GAMMA_ITERATION_LIMIT": "方差比估计达到迭代上限，需复核仅由 Fast3 支持的信号。",
    "GAMMA_CV_NONFINITE": "方差比的变异系数出现非有限值，需结合最终方差比及其他模型复核。",
    "GAMMA_EXTREME": "最终方差比中有绝对值达到 10¹² 的有限分量。此为数值诊断，请核对去掉 Fast3 后的区间与分级。",
    "GAMMA_NONFINITE": "最终方差比出现非有限值。本模型的命中仅供诊断。",
}


def usable(notes):
    return not {"H2_DEFAULTED", "GAMMA_NONFINITE"}.intersection(notes)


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
    # An out-of-range HE estimate and a failed HE fit use different messages.
    # Estimating 0.5 from data is distinct from substituting it.
    if re.search(r"\b(?:reset the heritability|heritability was set) to be 50\s*%", summary):
        notes.append("H2_DEFAULTED")
    if "iterations finished reach to" in summary:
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
