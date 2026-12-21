"""The serial Fast3 SNP interface counts indices relative to each call."""
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from workflow.fast3 import validate_evidence
from workflow.scripts.stage05.stage05_io import write_lod_results

ROOT = Path(__file__).resolve().parents[1]


class ScanBlocks(unittest.TestCase):
    @unittest.skipUnless(shutil.which("Rscript"), "Rscript required")
    def test_completion_follows_requested_scale_report(self):
        # Run the wrapper's reporting expressions after a simulated successful scan.
        program = r'''
expr <- parse(commandArgs(TRUE)[1])
finish <- tail(expr, 2L)
mode <- "full"
args <- rep("unused",10L)
source <- function(...) NULL
scale_report <- function(...) stop("probe failed")
out <- capture.output(failed <- try(eval(finish),silent=TRUE))
stopifnot(inherits(failed,"try-error"), !("FAST3_QTN_DONE" %in% out))
scale_report <- function(...) cat("probe ready\n")
stopifnot(identical(capture.output(eval(finish)),c("probe ready","FAST3_QTN_DONE")))
args <- args[1:9]
stopifnot(identical(capture.output(eval(finish)),"FAST3_QTN_DONE"))
'''
        subprocess.run(["Rscript", "-e", program, ROOT/"workflow/scripts/stage05/run_fast3_qtn.R"],
                       check=True)

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript required")
    def test_global_indices_keep_unrounded_candidates_and_block_order(self):
        with tempfile.TemporaryDirectory() as d:
            script = Path(d) / "check.R"
            script.write_text(r'''
source(commandArgs(TRUE)[1])
model <- list(Traitname="grain",varRatioTable=matrix(1:6,2L))
writeLines(as.character(1:19),"test.bim")
setPLINKobjInCPP_NCII <- function(...) NULL
closegenofile_R_NCII <- function() NULL
openOutfile_single_NCII <- function(overwrite,path,type) {
    tmp <<- path
    TRUE
}
# The native kernel emits local zero-based offsets for the in-memory hits.
mainMarkerInCPP_NCII <- function(ids,miss,maf,mac,method,py,ratios,xx,xv,cut,write) {
    stopifnot(miss==.15,maf==0,mac==.5,method=="best_guess",write,cut==.1,
              identical(ratios,model$varRatioTable))
    id <- as.integer(ids)
    if (fail && 11L %in% id) stop("bad block")
    p <- rep(.5,length(id))
    p[id %in% hits] <- .00999999999
    writeLines(c("MarkerID,CHR,POS,pval",sprintf("s%d,1,%d,%.2f",id,id+1,p)),tmp)
    k <- which(p<=cut)
    list(MarkerID=paste0("s",id)[k], CHR=rep("1",length(k)),POS=as.character(id[k]+1),
         pval=p[k], Index_C=k-1)
}
pSelect_cpp_NCII <- function(marker,right,chr,chr2,pos,pos2,p,index,a,b,radius,limit,cor,type) {
    stopifnot(identical(as.numeric(index),hits),all(p<.01),all(marker==paste0("s",index)),
              all(as.integer(pos)==index+1),a==.01,b==.1,radius==20000,cor==0,
              all(limit==c(20000,50)),type=="SNP")
    list(Index_C=index)
}
fail <- FALSE
for (hits in list(c(0,1,4,16,18), c(11), numeric())) {
    dir <- tempfile()
    dir.create(dir)
    result <- scan_fast3("test",model,dir,4L,.01,20000,19L)
    stopifnot(identical(result,hits))
    f <- file.path(dir,"grain_midresult.csv")
    stopifnot(identical(read.csv(f)$POS,1:19))
    stopifnot(inherits(try(scan_fast3("test",model,dir,4L,.01,20000,19L),silent=TRUE),"try-error"))
}

fail <- TRUE
dir <- tempfile()
dir.create(dir)
bad <- suppressWarnings(try(scan_fast3("test",model,dir,4L,.01,20000,19L),silent=TRUE))
stopifnot(inherits(bad,"try-error"),grepl("bad block",bad),!file.exists(file.path(dir,"grain_midresult.csv")))
''')
            subprocess.run(["Rscript", script, ROOT/"workflow/scripts/stage05/fast3_scan.R"],
                           cwd=d,check=True,text=True)


class ScreenAccounting(unittest.TestCase):
    def run_scan(self, root, pvalue, missing, *, hit=False):
        args = SimpleNamespace(out_sig=str(root/"sig"), out_manht=str(root/"manht"),
                               out_withheld=root/"held", out_audit=root/"audit",
                               bim=root/"ref.bim", min_lod=3)
        args.bim.write_text("1 s1 0 24 C T\n1 s2 0 44 T A\n")
        scan = root/"mid.csv"
        scan.write_text("MarkerID,CHR,POS,Counts_Alt,Freq_Alt,missingRate,Waldst,pval\n"
                        f"s1,1,24,0,.04,{missing},nan,{pvalue}\ns2,1,44,12,.12,.01,2.0,.31\n")
        rows = iter([["SNP","CHR","POS","LOD"],["s1","1","24","4"]]) if hit else iter([])
        audit = {"result_status":"TABLE" if hit else "NO_QTN","calibration":"full"}
        write_lod_results(args,"fast3_qtn",rows,scan,audit,eligible=True)
        return audit

    def test_report_omitted_markers_without_fabricating_a_hit(self):
        with tempfile.TemporaryDirectory() as d:
            audit = self.run_scan(Path(d),"nan",.19)
            self.assertEqual((audit["n_midresult"],audit["n_manht"],audit["n_screen_filtered"]),(2,1,1))
            self.assertEqual(audit["screen_method"],"native_serial_blocks")
            self.assertNotIn("s1",(Path(d)/"manht").read_text())

    def test_inconsistent_summary_does_not_reach_the_report(self):
        audit = dict(model="fast3_qtn", calibration="original", screen_method="original_control",
                     result_status="NO_QTN", evidence="ELIGIBLE", n_withheld_lod=0, n_sig=0,
                     fit_notes=[], panel_snps=12, n_midresult=12, n_manht=11, n_screen_filtered=1)
        validate_evidence(audit)
        for key, value in (("n_manht", 10), ("n_screen_filtered", None), ("panel_snps", 13),
                           ("screen_method", "native_serial_blocks")):
            with self.assertRaisesRegex(ValueError, "screen"):
                validate_evidence(dict(audit, **{key: value}))

    def test_unexplained_missing_record_and_filtered_hit_stop(self):
        for missing,hit in ((.01,False),(.19,True)):
            with tempfile.TemporaryDirectory() as d, self.assertRaises(ValueError):
                self.run_scan(Path(d),"nan",missing,hit=hit)
