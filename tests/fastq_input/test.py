import os
import os.path
import stat
import unittest

import tests.base_test
import tests.output_parser as output_parser
import tests.test_config
import tests.util

# Stands in for STAR so that the test does not need a genome index. It
# writes its arguments to a file and provides the BAM that has the name of
# the FASTQ file.
STAR_SCRIPT = '''#!/bin/bash
while [[ "$#" -gt 0 ]]; do
  case "$1" in
    --outFileNamePrefix) PREFIX="$2" ;;
    --readFilesIn) READS="$2" ;;
  esac
  ALL_ARGS+=("$1")
  shift
done
echo "${ALL_ARGS[@]}" > "${PREFIX}star_arguments"
cp "${READS%.R1.fastq}.bam" "${PREFIX}Aligned.sortedByCoord.out.bam"
'''


class FastqInputBaseTest(tests.base_test.BaseTest):
    def setUp(self):
        super().setUp()

        self._test_dir = os.path.join(tests.test_config.TEST_BASE_DIR,
                                      'fastq_input', self._sub_test_name())
        self._generated_input_dir = os.path.join(self._test_dir,
                                                 'generated_input')
        # The space checks that the path is quoted
        self._star_dir = os.path.join(self._test_dir, 'star dir')
        self._out_dir = os.path.join(self._test_dir, 'out')
        self._tmp_dir = os.path.join(self._test_dir, 'tmp')
        tests.util.recreate_dirs([
            self._generated_input_dir, self._star_dir, self._out_dir,
            self._tmp_dir,
            self._command_output_dir()
        ])

        self._read_length = 50
        self._star_path = os.path.join(self._star_dir, 'STAR')
        self._gtf_path = os.path.join(self._generated_input_dir, 'test.gtf')
        self._create_gtf_from_transcripts(
            self._gtf_path, [[(1, 100), (201, 300), (401, 500)]])
        inclusion_read = ([[76, 100], [201, 300]], [[401, 475]])
        skipping_read = ([[76, 100], [401, 425]], [[430, 479]])
        self._s1_path = self._create_sample('s1', inclusion_read)
        self._s2_path = self._create_sample('s2', skipping_read)

    def _sub_test_name(self):
        self.fail('derived classes need to override _sub_test_name')

    def _command_output_dir(self):
        return os.path.join(self._test_dir, 'command_output')

    def _create_sample(self, name, read):
        base_path = os.path.join(self._generated_input_dir, name)
        bam = self._create_bam_from_paired_read_coords(
            '{}.bam'.format(base_path), 1000, self._read_length, [read])
        self.assertFalse(bam.write())
        fastq_paths = [
            '{}.R{}.fastq'.format(base_path, mate) for mate in [1, 2]
        ]
        sample_path = '{}.txt'.format(base_path)
        with open(sample_path, 'wt') as handle:
            handle.write(':'.join(fastq_paths))

        return sample_path

    def _rmats_arguments(self):
        return [
            '--s1', self._s1_path, '--s2', self._s2_path, '--gtf',
            self._gtf_path, '--bi', self._generated_input_dir, '--star',
            self._star_path, '--od', self._out_dir, '--tmp', self._tmp_dir,
            '-t', 'paired', '--readLength',
            str(self._read_length)
        ]


class StarPathTest(FastqInputBaseTest):
    def setUp(self):
        super().setUp()
        with open(self._star_path, 'wt') as handle:
            handle.write(STAR_SCRIPT)

        os.chmod(self._star_path, stat.S_IRWXU)

    def _sub_test_name(self):
        return 'star_path'

    def test(self):
        self._run_test()

    def _check_results(self):
        self._check_no_error_results()
        with open(self._get_stdout_file_name(), 'rt') as handle:
            tests.util.assert_some_line_has(
                self, handle.readlines(),
                'aligning with {}'.format(self._star_path))

        argument_files = [
            os.path.join(root, name)
            for root, _, names in os.walk(self._tmp_dir) for name in names
            if name == 'star_arguments'
        ]
        self.assertEqual(len(argument_files), 2)
        for path in argument_files:
            with open(path, 'rt') as handle:
                arguments = handle.read()

            self.assertIn('--twopassMode Basic', arguments)
            self.assertIn('--alignEndsType EndToEnd', arguments)

        se_mats_jc_path = os.path.join(self._out_dir, 'SE.MATS.JC.txt')
        _, rows, error = output_parser.parse_mats_jc(se_mats_jc_path)
        self.assertFalse(error)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]['SJC_SAMPLE_1'], '0')
        self.assertNotEqual(rows[0]['IJC_SAMPLE_1'], '0')
        self.assertEqual(rows[0]['IJC_SAMPLE_2'], '0')
        self.assertEqual(rows[0]['SJC_SAMPLE_2'], '1')


class MissingStarTest(FastqInputBaseTest):
    def _sub_test_name(self):
        return 'missing_star'

    def test(self):
        self._run_test()

    def _check_results(self):
        self.assertNotEqual(self._rmats_return_code, 0)
        with open(self._get_stderr_file_name(), 'rt') as handle:
            tests.util.assert_some_line_has(
                self, handle.readlines(),
                'ERROR: --star {} is not an executable file'.format(
                    self._star_path))


if __name__ == '__main__':
    unittest.main(verbosity=2)
