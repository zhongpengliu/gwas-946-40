"""Check the matched score and LD against direct GLS, including exact collinearity."""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np

from workflow.scripts.stage09.matched_ld import build_model, load_model
from workflow.scripts.stage09.run_susie_inf_psd import z_ld_ratio


class TestMatchedInputs(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(42)
        self.n = 28
        genotypes = rng.normal(size=(self.n, 9))
        self.k = genotypes @ genotypes.T / 9
        self.x = rng.normal(size=(self.n, 40))
        self.x[:, -1] = self.x[:, 0]
        self.c = np.column_stack([np.ones(self.n), genotypes[:, :3]])
        self.y = rng.normal(size=self.n) + self.x[:, 2] - self.c[:, 1]

    def test_paired_z_and_ld_match_direct_gls(self):
        for ratio, meansq in [(0., 1.), (.77, 2.3), (40., .4)]:
            model = build_model(self.k, self.c, self.y, ratio, meansq)
            x = np.column_stack((self.x, self.c[:, 1], np.ones(self.n)))
            G, score, keep = model.scores(x)
            np.testing.assert_array_equal(keep, [True]*40+[False]*2)
            # Independent projection from the inverse covariance and the two normal equations.
            W = np.linalg.inv(np.eye(self.n) + ratio*self.k)
            P = W - W@self.c@np.linalg.inv(self.c.T@W@self.c)@self.c.T@W
            D = self.x.T @ P @ self.x
            norm = np.sqrt(D.diagonal())
            z = self.x.T@P@self.y / norm * np.sqrt(self.n*meansq/(self.y@P@self.y))
            np.testing.assert_allclose(score, z, atol=1e-10)
            np.testing.assert_allclose(G.T@G / self.n, D/np.outer(norm,norm), atol=1e-10)
            self.assertLessEqual(z_ld_ratio(G, score, meansq), 1 + 1e-10)

    def test_sample_order_shifts_and_dosage_orientation(self):
        _, score, _ = build_model(self.k, self.c, self.y, 2., 1.).scores(self.x)
        p = np.arange(self.n)[::-1]
        model = build_model(self.k[np.ix_(p,p)], self.c[p], self.y[p]*.1+100, 2., 1.)
        _, other, _ = model.scores(2. - self.x[p])
        np.testing.assert_allclose(other, -score, atol=1e-10)

    def test_bad_model_cannot_fall_back_to_raw_ld(self):
        a = self.k.copy()
        a[0,1] += .1
        for kin,cov,y,r in [(a,self.c,self.y,1.), (self.k,self.c,self.y,np.inf),
                            (-np.eye(self.n),self.c,self.y,2.), (self.k,self.c[:,1:],self.y,1.),
                            (self.k,np.column_stack((self.c,self.c[:,1])),self.y,1.),
                            (self.k,self.c,self.c[:,2]+8,1.), (self.k,self.c,np.ones(self.n),1.)]:
            with self.subTest(r=r), self.assertRaises(ValueError):
                build_model(kin,cov,y,r,1.)

    def test_panel_subset_and_exact_gemma_phenotype(self):
        with TemporaryDirectory() as folder:
            d = Path(folder)
            args = SimpleNamespace(kin=d/"kin", covariates=d/"cov", gemma_log=d/"log",
                                   trait_file=d/"values", gemma_pheno=d/"gemma", meansq=1.)
            np.savetxt(args.kin,self.k)
            np.savetxt(args.covariates,self.c)
            full = self.y.copy()
            full[[4,6]] = np.nan
            full[5] = -9.
            use = np.isfinite(full)
            text = "".join(f"{v}\n" if np.isfinite(v) else "NA\n" for v in full)
            args.gemma_pheno.write_text(text)
            args.trait_file.write_text("".join(f"I{i} {v}\n" for i,v in enumerate(text.splitlines())))
            args.gemma_log.write_text(f"## Command Line Input = gemma -p {args.gemma_pheno} -k {args.kin} -c {args.covariates}\n"
                                      "## number of total individuals = 28\n## number of analyzed individuals = 26\n"
                                      "## number of total SNPs/var = 40\n## number of analyzed SNPs/var = 40\n"
                                      "## vg estimate in the null model = 3\n## ve estimate in the null model = 2\n")
            model = load_model(args,full)
            direct = build_model(self.k[np.ix_(use,use)],self.c[use],full[use],1.5,1.)
            np.testing.assert_allclose(model.scores(self.x[use])[1],direct.scores(self.x[use])[1])
            original = args.gemma_log.read_text()
            for path in [args.gemma_pheno, args.kin, args.covariates]:
                args.gemma_log.write_text(original.replace(str(path),str(path)+".wrong"))
                with self.assertRaisesRegex(ValueError, "GEMMA null model"):
                    load_model(args,full)
            args.gemma_log.write_text(original)
            args.gemma_pheno.write_text(text.replace("-9.0","-8.0"))
            with self.assertRaisesRegex(ValueError, "phenotype"):
                load_model(args,full)
            args.gemma_pheno.write_text(text)
            np.savetxt(args.kin,self.k[use][:,use])
            with self.assertRaisesRegex(ValueError, "panel"):
                load_model(args,full)
