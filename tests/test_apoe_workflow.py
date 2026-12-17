import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "apoe_workflow.py"
SNAKEFILE = SCRIPT.parents[1] / "Snakefile"


class ApoeWorkflowTests(unittest.TestCase):
    def test_final_targets_require_both_branches(self):
        snakefile = SNAKEFILE.read_text(encoding="utf-8")
        self.assertIn('APOE_STATUSES = ["withAPOE", "noAPOE"]', snakefile)
        self.assertIn("apoe_status=APOE_STATUSES", snakefile)
        self.assertIn(
            "results/{cohort}/{dataset}/{cohort}_phi{phi}_chrAll_{apoe_status}_scores.txt",
            snakefile,
        )
        self.assertIn(
            "results/{cohort}/{dataset}/{cohort}_phi{phi}_chrAll_{apoe_status}_pgsc_calc.txt",
            snakefile,
        )

    def test_split_keeps_and_removes_inclusive_interval(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temp = Path(temporary_directory)
            weights = temp / "weights.txt"
            bim = temp / "cohort.bim"
            with_apoe = temp / "withAPOE.txt"
            no_apoe = temp / "noAPOE.txt"
            weights.write_text(
                "19 rsStart 44909053 A G 0.1\n"
                "chr19 rsEnd 45912650 A G 0.2\n"
                "19 rsBefore 44909052 A G 0.3\n"
                "1 rsOtherChr 44909053 A G 0.4\n",
                encoding="utf-8",
            )
            bim.write_text(
                "19 rsStart 0 44909053 A G\n"
                "19 rsEnd 0 45912650 A G\n"
                "19 rsBefore 0 44909052 A G\n"
                "1 rsOtherChr 0 44909053 A G\n",
                encoding="utf-8",
            )

            subprocess.run(
                [
                    sys.executable, str(SCRIPT), "split",
                    "--input", str(weights),
                    "--genotype-bim", str(bim),
                    "--with-apoe", str(with_apoe),
                    "--no-apoe", str(no_apoe),
                    "--chrom", "19",
                    "--start", "44909053",
                    "--end", "45912650",
                ],
                check=True,
                capture_output=True,
                text=True,
            )

            self.assertEqual(with_apoe.read_text(encoding="utf-8"), weights.read_text(encoding="utf-8"))
            self.assertEqual(
                no_apoe.read_text(encoding="utf-8"),
                "19 rsBefore 44909052 A G 0.3\n"
                "1 rsOtherChr 44909053 A G 0.4\n",
            )

    def test_split_fails_when_apoe_variants_were_filtered_from_genotypes(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temp = Path(temporary_directory)
            weights = temp / "weights.txt"
            bim = temp / "cohort.bim"
            with_apoe = temp / "withAPOE.txt"
            no_apoe = temp / "noAPOE.txt"
            weights.write_text("19 rsMissing 45412079 T C 0.25\n", encoding="utf-8")
            bim.write_text("19 rsOther 0 45412079 T C\n", encoding="utf-8")

            result = subprocess.run(
                [
                    sys.executable, str(SCRIPT), "split",
                    "--input", str(weights),
                    "--genotype-bim", str(bim),
                    "--with-apoe", str(with_apoe),
                    "--no-apoe", str(no_apoe),
                    "--chrom", "19",
                    "--start", "44909053",
                    "--end", "45912650",
                ],
                check=False,
                capture_output=True,
                text=True,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("No weighted APOE variants remain", result.stderr)
            self.assertFalse(with_apoe.exists())
            self.assertFalse(no_apoe.exists())

    def test_pgsc_metadata_matches_each_weight_branch(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temp = Path(temporary_directory)
            weights = temp / "weights.txt"
            weights.write_text("19 rs1 44909053 A G 0.1\n", encoding="utf-8")

            outputs = {}
            for status in ("withAPOE", "noAPOE"):
                output = temp / f"{status}.txt"
                subprocess.run(
                    [
                        sys.executable, str(SCRIPT), "format-pgsc",
                        "--input", str(weights),
                        "--output", str(output),
                        "--cohort", "ADGC",
                        "--dataset", "SleepDurationFactor",
                        "--phi", "auto",
                        "--apoe-status", status,
                        "--genome-build", "GRCh37",
                    ],
                    check=True,
                    capture_output=True,
                    text=True,
                )
                outputs[status] = output.read_text(encoding="utf-8")

            self.assertIn("#pgs_name=ADGC_phiauto_chrAll_withAPOE_pst_eff_a1_b0.5_phiauto", outputs["withAPOE"])
            self.assertIn("#pgs_name=ADGC_phiauto_chrAll_noAPOE_pst_eff_a1_b0.5_phiauto", outputs["noAPOE"])
            for output in outputs.values():
                self.assertIn("#trait_reported=SleepDurationFactor", output)
                self.assertIn("#genome_build=GRCh37", output)
                self.assertIn("19\t44909053\tA\tG\t0.1", output)
            self.assertNotEqual(outputs["withAPOE"], outputs["noAPOE"])


if __name__ == "__main__":
    unittest.main()
