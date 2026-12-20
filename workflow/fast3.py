"""Fast3 QTN 拟合日志、命中资格和报告用语。按 Fast3VmrMLM 3.0 校验。"""
import csv
import math
import re


NOTICES = {
    "HE_FALLBACK": (
        "空模型改用 HE 回归，HEseed 控制另一次有放回的材料对抽样。原生更新对表型尺度和内部容差敏感，首轮归零不代表遗传方差为零。"
        "它会影响方差分量，全量标记校准无法消除这种敏感性。请核对其他模型的独立证据。"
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


def exclusion_reasons(notes):
    return [n for n in notes if n in {"HE_FALLBACK", "H2_DEFAULTED", "GAMMA_NONFINITE"}]


def usable(notes):
    return not exclusion_reasons(notes)


def null_summary(rows, decision, notes):
    """Check the saved AI recurrence, including the stop criterion, before admitting any calls."""
    if decision not in {"AI_CHECKED", "HE_NATIVE", "HE_AFTER_AI"} or not 1 <= len(rows) <= 20:
        raise ValueError("Missing or invalid Fast3 null-model history")
    if decision.startswith("HE_") != ("HE_FALLBACK" in notes):
        raise ValueError("Fast3 HE decision disagrees with the fit log")
    previous = None
    for i, row in enumerate(rows, 1):
        start = float(row["Previous_E"]), float(row["Previous_G"])
        end = float(row["E"]), float(row["G"])
        if (int(row["Round"]) != i or (previous is not None and start != previous)
                or not all(map(math.isfinite, (*start, *end))) or end[0] <= 0
                or (i == 1 and (start[0] <= 0 or start[1] != 0))):
            raise ValueError(f"Invalid Fast3 AI step {i}")
        change = max(abs(a-b)/(abs(a)+abs(b)+0.02) for a, b in zip(start, end))
        if not math.isclose(change, float(row["Change"]), rel_tol=1e-10, abs_tol=1e-12):
            raise ValueError("Fast3 AI step size differs from the saved variance pair")
        if (i < len(rows)) != (row["Status"] == "CONTINUE"):
            raise ValueError("Incomplete Fast3 AI history")
        if i < len(rows) and (end[1] <= 0 or change < .02 or max(end) > 2500):
            raise ValueError("Fast3 AI continued after a stop condition")
        previous = end
    if decision == "AI_CHECKED" and (row["Status"] != "CONVERGED" or len(rows) >= 20
                                      or end[1] <= 1e-4 or change >= .02):
        raise ValueError("Fast3 variance pair failed its convergence check")
    if decision == "HE_AFTER_AI" and row["Status"] == "CONVERGED":
        raise ValueError("Unexpected HE regression after convergence")
    return dict(decision=decision, rounds=len(rows), change=change, status=row["Status"])


def null_record(rows, notes):
    """The variance pair used for the scan must agree with the reported fit."""
    if not rows:
        raise ValueError("Missing Fast3 null-model history")
    first = rows[0]
    result = null_summary(rows, first["Decision"], notes)
    fields = ["Native_E", "Native_G", "Applied_E", "Applied_G"]
    if any(any(r[k] != first[k] for k in fields + ["Decision"]) for r in rows):
        raise ValueError("Conflicting Fast3 null-model summaries")
    if not all(math.isfinite(float(first[k])) and float(first[k]) > 0 for k in fields):
        raise ValueError("Invalid Fast3 variance component")
    native = [float(first["Native_" + s]) for s in ("E", "G")]
    applied = [float(first["Applied_" + s]) for s in ("E", "G")]
    if result["decision"] == "AI_CHECKED" and applied != [float(rows[-1][k]) for k in ("E", "G")]:
        raise ValueError("Fast3 applied the wrong AI variance pair")
    if result["decision"] == "HE_NATIVE" and applied != native:
        raise ValueError("Fast3 native HE pair changed")
    return dict(result, native=native, applied=applied)


def null_message(fit):
    decision = fit["decision"]
    if decision == "NATIVE_CONTROL":
        return ("原生对照沿用软件自报的收敛状态，可能在第一轮提前结束。"
                "3.0 原生并行入口与串行入口读取方差比和执行缺失过滤的方式有差异。仅用于复核旧结果。")
    if decision in {"DISABLED", "NOT_RECORDED"}:
        return ""
    if decision == "HE_NATIVE":
        message = "原生空模型已转 HE，保留原拟合。"
    elif decision == "HE_AFTER_AI":
        message = "复核时 AI-REML 未得到可用解，转入原生 HE 回归。"
    else:
        message = "AI-REML 逐轮保留更新前的数值，按原阈值 0.02 检查收敛。"
    return (message + f"复核 {fit['rounds']} 轮，末次相对变化 {fit['change']:.6g}（{fit['status']}）。"
            "方差轨迹见 Stage05 的 raw 目录内 null_fit.tsv。")


def validate_evidence(audit):
    """Check the admission decision independently of whether Fast3 found a QTN."""
    notes = audit["fit_notes"]
    if audit["model"] != "fast3_qtn" or not isinstance(notes, list) or set(notes) - NOTICES.keys():
        raise ValueError("Invalid Fast3 fit audit")
    if audit.get("calibration") == "full":
        if null_record(audit.get("null_history", []), notes) != audit.get("null_fit"):
            raise ValueError("Fast3 null history differs from the fit summary")
    # Earlier audits have neither field. New summaries must account for every raw row.
    if "screen_method" in audit or "n_screen_filtered" in audit:
        fields = ("panel_snps", "n_midresult", "n_manht", "n_screen_filtered")
        total, raw, tested, filtered = (audit.get(k) for k in fields)
        method = "native_serial_blocks" if audit.get("calibration") == "full" else "original_control"
        if (audit.get("screen_method") != method or any(type(audit.get(k)) is not int for k in fields)
                or total != raw or tested <= 0 or filtered < 0 or tested + filtered != raw):
            raise ValueError("Inconsistent Fast3 screen method or marker counts")
    eligible = usable(notes)
    if not eligible and audit.get("n_sig") != 0:
        raise ValueError("Fast3 diagnostic-only fit cannot contribute hits")
    if audit.get("evidence") != ("ELIGIBLE" if eligible else "DIAGNOSTIC_ONLY"):
        raise ValueError("Inconsistent Fast3 evidence status")
    counts = [audit.get(key) for key in ("n_sig", "n_withheld_lod")]
    if (any(type(n) is not int or n < 0 for n in counts)
            or (eligible and counts[1]) or (audit["result_status"] == "NO_QTN" and any(counts))):
        raise ValueError("Inconsistent Fast3 LOD counts")


def check_consensus_input(audit, held_path, hits):
    validate_evidence(audit)
    if sum(h["MODEL"] == "fast3_qtn" for h in hits) != audit["n_sig"]:
        raise ValueError("Fast3 consensus input disagrees with audit")
    with held_path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not {"Reason", "MODEL", "LOD", "SNP"} <= set(reader.fieldnames or []):
            raise ValueError("Missing Fast3 diagnostic columns")
        reasons = ",".join(exclusion_reasons(audit["fit_notes"]))
        rows = list(reader)
        if (len(rows) != audit["n_withheld_lod"] or
                any(r["Reason"] != reasons or r["MODEL"] != "fast3_qtn" or not r["SNP"]
                    or not audit["min_lod"] <= float(r["LOD"]) < math.inf for r in rows)):
            raise ValueError("Fast3 diagnostic rows disagree with audit")


def diagnostic_message(n):
    return (f"{n} 条 LOD 命中仅供诊断。Fast3 对正式共识贡献 0 条，区间及分级由其余模型决定。"
            "明细见 Stage05_MultiLocus_GWAS/fast3_qtn/fast3_qtn.withheld.tsv。"
            "此时去掉 Fast3 的对照与正式输入相同，不能据此判断拟合稳定。")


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
