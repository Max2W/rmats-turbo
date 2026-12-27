import glob
import os.path
import random
import unittest

import tests.bam
import tests.base_test
import tests.test_config
import tests.util


class BamReaderBaseTest(tests.base_test.BaseTest):
    def setUp(self):
        super().setUp()

        self._test_base_dir = tests.test_config.TEST_BASE_DIR
        self._test_dir = os.path.join(self._test_base_dir, 'bam_reader',
                                      self._sub_test_name())
        self._generated_input_dir = os.path.join(self._test_dir,
                                                 'generated_input')
        tests.util.recreate_dirs(
            [self._generated_input_dir,
             self._command_output_dir()])

        self._read_length = 50
        self._chromosome_length = 100000
        self._random = random.Random(1)
        self._bams_path = os.path.join(self._generated_input_dir, 'b1.txt')
        self._gtf_path = os.path.join(self._generated_input_dir, 'test.gtf')

        # Set for each run
        self._run_name = None
        self._task = None
        self._extra_arguments = None

    def _sub_test_name(self):
        self.fail('derived classes need to override _sub_test_name')

    def _command_output_dir(self):
        return os.path.join(self._test_dir, 'command_output')

    def _tmp_dir(self, run_name):
        return os.path.join(self._test_dir, run_name, 'tmp')

    def _rmats_arguments(self):
        return [
            '--b1', self._bams_path, '--gtf', self._gtf_path, '--od',
            os.path.join(self._test_dir, self._run_name, 'out'), '--tmp',
            self._tmp_dir(self._run_name), '--readLength',
            str(self._read_length), '--task', self._task, '--statoff'
        ] + self._extra_arguments

    def _run(self, run_name, extra_arguments, task='prep', keep_tmp=False):
        self._run_name = run_name
        self._task = task
        self._extra_arguments = extra_arguments
        if not keep_tmp:
            tests.util.recreate_dirs([self._tmp_dir(run_name)])

        self._run_rmats()

    # Exons are chosen so that genes overlap each other, exons within a gene
    # overlap each other, and genes span multiple 1000 nt bins.
    def _create_random_gtf(self):
        exons_by_transcript = list()
        genes = list()
        strands = list()
        for gene_i in range(1, 9):
            strand = self._random.choice(['+', '-'])
            start = self._random.randint(1, 8000)
            sites = sorted(
                self._random.sample(range(start, start + 4000, 20), 16))
            exons = [(sites[i], sites[i + 1] + self._random.randint(-3, 3))
                     for i in range(0, len(sites), 2)]
            for _ in range(4):
                num_exons = self._random.randint(1, len(exons))
                transcript = sorted(self._random.sample(exons, num_exons))
                if self._random.random() < 0.3:
                    last_start, last_end = transcript[-1]
                    transcript[-1] = (last_start, last_end + 7)

                exons_by_transcript.append(transcript)
                genes.append(gene_i)
                strands.append(strand)

        self._create_gtf_from_transcripts(self._gtf_path,
                                          exons_by_transcript,
                                          genes=genes,
                                          strands=strands)
        return exons_by_transcript

    # Follows a transcript, but sometimes with changes that make the read
    # novel or that should lead to it being filtered out.
    def _create_random_read(self, read_i, transcript):
        length = self._read_length
        if self._random.random() < 0.1:
            length += self._random.choice([-5, -1, 3])

        first_exon = self._random.randrange(len(transcript))
        start = self._random.randint(*transcript[first_exon])
        cigar = list()
        remaining = length
        coord = start
        for exon_i in range(first_exon, len(transcript)):
            exon_end = transcript[exon_i][1]
            if self._random.random() < 0.05:
                exon_end += self._random.choice([-2, 60])

            is_last = exon_i == len(transcript) - 1
            size = max(1, min(remaining, exon_end - coord + 1))
            if is_last or size == remaining:
                cigar.append([remaining, 'M'])
                break

            next_start = transcript[exon_i + 1][0]
            skip = next_start - (coord + size)
            if skip < 1:
                cigar.append([remaining, 'M'])
                break

            cigar.append([size, 'M'])
            cigar.append([skip, 'N'])
            remaining -= size
            coord = next_start

        # Add a block that is before or after the exons in the transcript
        if self._random.random() < 0.1:
            distance = self._random.randint(20, 1000)
            if self._random.random() < 0.5 and start > distance:
                cigar[0][0] = max(1, cigar[0][0] - 10)
                cigar[:0] = [[10, 'M'], [distance - 10, 'N']]
                start -= distance
            else:
                cigar[-1][0] = max(1, cigar[-1][0] - 10)
                cigar.extend([[distance, 'N'], [10, 'M']])

        other_type = self._random.random()
        if other_type < 0.05:
            cigar.insert(0, [self._random.randint(1, 5), 'S'])
        elif other_type < 0.1:
            cigar.append([self._random.randint(1, 5), 'H'])
        elif other_type < 0.12:
            cigar = [[length // 2, 'M'], [1, 'I'], [length // 2, 'M']]

        read = tests.bam.Read()
        read.ref_seq_name = self._random.choice(['1'] * 20 + ['chr1', '2'])
        read.ref_seq_len = self._chromosome_length
        read.template_name = tests.util.template_name_str([read_i])
        read.start_coord = start
        read.cigar = ''.join('{}{}'.format(n, op) for n, op in cigar)
        read.has_multiple_segments = True
        read.all_segments_aligned = self._random.random() < 0.95
        read.is_reversed = self._random.random() < 0.5
        read.next_segment_is_reversed = (read.is_reversed ==
                                         (self._random.random() < 0.05))
        read.is_first_segment = self._random.random() < 0.5
        read.is_last_segment = not read.is_first_segment
        read.number_of_alignments = self._random.choice([1] * 20 + [2, 300])
        return read

    def _create_random_bams(self, num_bams, num_reads):
        transcripts = self._create_random_gtf()
        bams = list()
        for bam_i in range(num_bams):
            bam = tests.bam.BAM()
            bam.path = os.path.join(self._generated_input_dir,
                                    'rep_{}.bam'.format(bam_i))
            bam.reads = [
                self._create_random_read(i, self._random.choice(transcripts))
                for i in range(num_reads)
            ]
            bams.append(bam)

        self._write_bams(bams, self._bams_path)
        return [bam.path for bam in bams]

    def _check_error(self, expected):
        self.assertNotEqual(self._rmats_return_code, 0)
        with open(self._get_stderr_file_name(), 'rt') as handle:
            tests.util.assert_some_line_has(self, handle.readlines(), expected)


class SameOutputTest(BamReaderBaseTest):
    def _sub_test_name(self):
        return 'same_output'

    # The part of the file name after the timestamp -> contents
    def _read_tmp_files(self, run_name):
        contents = dict()
        for path in glob.glob(os.path.join(self._tmp_dir(run_name), '*')):
            with open(path, 'rt') as handle:
                name = os.path.basename(path)
                contents[name.split('_', 4)[-1]] = handle.read()

        return contents

    def test(self):
        self._create_random_bams(3, 4000)
        outcomes_without_reads = {
            'USED', 'NOT_PAIRED', 'NOT_NH_1', 'NOT_EXPECTED_CIGAR',
            'NOT_EXPECTED_READ_LENGTH', 'NOT_EXPECTED_STRAND',
            'EXON_NOT_MATCHED_TO_ANNOTATION',
            'JUNCTION_NOT_MATCHED_TO_ANNOTATION', 'CLIPPED'
        }
        for options in [
            [],
            ['--libType', 'fr-firststrand'],
            ['--libType', 'fr-secondstrand', '--anchorLength', '4'],
            ['-t', 'single'],
            ['-t', 'single', '--libType', 'fr-firststrand'],
            ['-t', 'single', '--libType', 'fr-secondstrand'],
            ['--allow-clipping', '--anchorLength', '30'],
            ['--variable-read-length', '--allow-clipping'],
            ['--novelSS'],
            [
                '--novelSS', '--mil', '10', '--variable-read-length',
                '--allow-clipping', '--anchorLength', '3'
            ],
        ]:
            self._run('legacy', options + ['--legacy-bam-reader'])
            self._check_no_error_results()
            expected = self._read_tmp_files('legacy')
            # 3 .rmats files and the read outcomes
            self.assertEqual(len(expected), 4)
            for line in expected['read_outcomes_by_bam.txt'].splitlines():
                name, _, count = line.partition(': ')
                if count not in ['', '0']:
                    outcomes_without_reads.discard(name)

            # With 17 threads BAMs are also processed at the same time
            for num_threads in [1, 4, 17]:
                with self.subTest(options=options, num_threads=num_threads):
                    self._run('new',
                              options + ['--nthread', str(num_threads)])
                    self._check_no_error_results()
                    self.assertEqual(self._read_tmp_files('new'), expected)

        # Check that the random reads cover all the ways to handle a read
        self.assertEqual(outcomes_without_reads, set())


class DamagedInputTest(BamReaderBaseTest):
    def _sub_test_name(self):
        return 'damaged_input'

    def _check_bam_error(self, expected):
        for num_threads in ['1', '4']:
            self._run('damaged', ['--nthread', num_threads])
            self._check_error(expected)
            # Partial results could be used by mistake in a later run
            self.assertEqual(os.listdir(self._tmp_dir('damaged')), list())

    def test_bam(self):
        good_path, bad_path = self._create_random_bams(2, 2000)
        with open(bad_path, 'rb') as handle:
            data = handle.read()

        os.remove(bad_path)
        self._check_bam_error('cannot open {}'.format(bad_path))

        corrupt = bytearray(data)
        corrupt[len(data) // 2] ^= 1
        for bad_data, expected in [
            (b'', 'truncated'),
            (data[:len(data) // 2], 'truncated'),
            (data[:-28], 'no end-of-file marker'),
            (bytes(corrupt), 'corrupt'),
            (b'@HD\tVN:1.4\n' * 10, 'not a BAM file'),
        ]:
            with self.subTest(expected=expected, size=len(bad_data)):
                with open(bad_path, 'wb') as handle:
                    handle.write(bad_data)

                self._check_bam_error(expected)
                self._check_error(bad_path)

        with open(bad_path, 'wb') as handle:
            handle.write(data)

        self._run('damaged', list())
        self._check_no_error_results()

    def test_dot_rmats(self):
        self._create_random_bams(1, 2000)
        self._run('prep', list())
        self._check_no_error_results()
        path, = glob.glob(os.path.join(self._tmp_dir('prep'), '*.rmats'))
        with open(path, 'rt') as handle:
            data = handle.read()

        self._run('prep', list(), task='post', keep_tmp=True)
        self._check_no_error_results()
        for size in [len(data) // 4, len(data) // 2, len(data) - 1]:
            with self.subTest(size=size):
                with open(path, 'wt') as handle:
                    handle.write(data[:size])

                self._run('prep', list(), task='post', keep_tmp=True)
                self._check_error('incomplete or corrupt')


if __name__ == '__main__':
    unittest.main(verbosity=2)
