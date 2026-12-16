import tempfile
import unittest
from importlib.resources import files
from pathlib import Path

import pandas as pd
from Bio import SeqIO

from pacu import PACU


class TestWorkflow(unittest.TestCase):
    """
    Tests for the SNP workflow.
    """

    def test_snp_workflow_iqtree(self) -> None:
        """
        Tests the SNP workflow with mixed input (Illumina + R10) and IQ-TREE tree construction.
        """
        with tempfile.TemporaryDirectory(prefix='pacu') as dir_:
            dir_out = Path(dir_, 'output')
            workflow = PACU(
                [
                    '--ref-fasta',
                    str(files('pacu').joinpath('resources/testdata/NC_002695.2-subset.fasta')),
                    '--ilmn-in',
                    str(files('pacu').joinpath('resources/testdata/bam/ilmn')),
                    '--ont-in',
                    str(files('pacu').joinpath('resources/testdata/bam/ont')),
                    '--dir-working',
                    str(dir_),
                    '--output',
                    str(dir_out),
                    '--threads',
                    '8',
                ]
            )
            workflow.run()

    def test_snp_workflow_mega(self) -> None:
        """
        Tests the SNP workflow with mixed input (Illumina + R10) and MEGA tree construction.
        """
        with tempfile.TemporaryDirectory(prefix='pacu') as dir_:
            dir_out = Path(dir_, 'output')
            workflow = PACU(
                [
                    '--ref-fasta',
                    str(files('pacu').joinpath('resources/testdata/NC_002695.2-subset.fasta')),
                    '--ilmn-in',
                    str(files('pacu').joinpath('resources/testdata/bam/ilmn')),
                    '--ont-in',
                    str(files('pacu').joinpath('resources/testdata/bam/ont')),
                    '--use-mega',
                    '--dir-working',
                    str(dir_),
                    '--output',
                    str(dir_out),
                    '--threads',
                    '8',
                ]
            )
            workflow.run()

    def test_snp_workflow_no_gubbins(self) -> None:
        """
        Tests the SNP workflow with mixed input (Illumina + R10) without the 'gubbins' step.
        """
        with tempfile.TemporaryDirectory(prefix='pacu') as dir_:
            dir_out = Path(dir_, 'output')
            workflow = PACU(
                [
                    '--ref-fasta',
                    str(files('pacu').joinpath('resources/testdata/NC_002695.2-subset.fasta')),
                    '--ilmn-in',
                    str(files('pacu').joinpath('resources/testdata/bam/ilmn')),
                    '--ont-in',
                    str(files('pacu').joinpath('resources/testdata/bam/ont')),
                    '--skip-gubbins',
                    '--dir-working',
                    str(dir_),
                    '--output',
                    str(dir_out),
                    '--threads',
                    '8',
                ]
            )
            workflow.run()

    def test_snp_workflow_include_ref(self) -> None:
        """
        Tests the SNP workflow with the reference genome included in the phylogeny.
        """
        with tempfile.TemporaryDirectory(prefix='pacu') as dir_:
            dir_out = Path(dir_, 'output')
            workflow = PACU(
                [
                    '--ref-fasta',
                    str(files('pacu').joinpath('resources/testdata/NC_002695.2-subset.fasta')),
                    '--ilmn-in',
                    str(files('pacu').joinpath('resources/testdata/bam/ilmn')),
                    '--ont-in',
                    str(files('pacu').joinpath('resources/testdata/bam/ont')),
                    '--include-ref',
                    '--skip-gubbins',
                    '--dir-working',
                    str(dir_),
                    '--output',
                    str(dir_out),
                    '--threads',
                    '8',
                ]
            )
            workflow.run()

            # Verify that the reference is included in the SNP matrix
            with Path(dir_, 'tree', 'snp_matrix.fasta').open() as handle:
                names = [seq.id for seq in SeqIO.parse(handle, 'fasta')]
            self.assertIn('reference', names)

            # Verify that the pairwise SNP distances are exported
            data_dist = pd.read_table(dir_out / 'snp_matrix' / 'snp_distances.tsv', index_col=0)
            self.assertCountEqual(data_dist.index, names)
            self.assertListEqual(list(data_dist.columns), list(data_dist.index))


if __name__ == '__main__':
    unittest.main()
