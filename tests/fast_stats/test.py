import math
import os.path
import random
import shutil
import unittest

import tests.base_test
import tests.output_parser as output_parser
import tests.test_config
import tests.util

EVENT_TYPES = ['SE', 'MXE', 'A3SS', 'A5SS', 'RI']
COUNT_TYPES = ['JC', 'JCEC']


class FastStatsBaseTest(tests.base_test.BaseTest):
    def setUp(self):
        super().setUp()

        self._test_base_dir = tests.test_config.TEST_BASE_DIR
        self._test_dir = os.path.join(self._test_base_dir, 'fast_stats',
                                      self._sub_dir())
        self._generated_input_dir = os.path.join(self._test_dir,
                                                 'generated_input')
        self._tmp_dir = os.path.join(self._test_dir, 'tmp')
        tests.util.recreate_dirs([
            self._generated_input_dir, self._tmp_dir,
            self._command_output_dir()
        ])
        self._extra_arguments = list()
        self._out_dir = None

    def _command_output_dir(self):
        return os.path.join(self._test_dir, 'command_output')

    def _rmats_arguments(self):
        return [
            '--od', self._out_dir, '--tmp', self._tmp_dir, '--task', 'stat'
        ] + self._extra_arguments

    def _run_with_arguments(self, name, arguments):
        self._extra_arguments = arguments
        self._out_dir = os.path.join(self._test_dir, name)
        if os.path.exists(self._out_dir):
            shutil.rmtree(self._out_dir)

        shutil.copytree(self._generated_input_dir, self._out_dir)
        self._run_test()
        return self._out_dir

    def _write_rows(self, name, header, rows):
        path = os.path.join(self._generated_input_dir, name)
        with open(path, 'wt') as handle:
            for columns in [header] + rows:
                handle.write('{}\n'.format('\t'.join(map(str, columns))))

    def _write_input(self, event_type, count_type, count_rows):
        definitions = [[
            i, '"gene_{}"'.format(i), '"symbol"', 'chr1', '+', 100 + i, 200 + i
        ] for i in range(len(count_rows))]
        self._write_rows(
            'fromGTF.{}.txt'.format(event_type),
            ['ID', 'GeneID', 'geneSymbol', 'chr', 'strand', 'start', 'end'],
            definitions)
        self._write_rows(
            '{}.raw.input.{}.txt'.format(count_type, event_type), [
                'ID', 'IJC_SAMPLE_1', 'SJC_SAMPLE_1', 'IJC_SAMPLE_2',
                'SJC_SAMPLE_2', 'IncFormLen', 'SkipFormLen'
            ], [[i] + row for i, row in enumerate(count_rows)])


class SameResultsTest(FastStatsBaseTest):
    """Compare to the results from --legacy-stats"""
    def _sub_dir(self):
        return 'same_results'

    def setUp(self):
        super().setUp()

        rng = random.Random(1)
        for event_type in EVENT_TYPES:
            for count_type in COUNT_TYPES:
                self._write_input(event_type, count_type,
                                  self._random_count_rows(rng, 200))

            self._write_rows('individualCounts.{}.txt'.format(event_type),
                             ['ID', 'some_count'],
                             [[i, '{},{}'.format(i, i)] for i in range(200)])

    def _random_count_rows(self, rng, num_rows):
        num_replicates_1 = rng.randint(1, 4)
        num_replicates_2 = rng.randint(1, 4)
        rows = list()
        for _ in range(num_rows):
            depth = math.exp(rng.uniform(0, 7))
            level_1 = rng.betavariate(0.6, 0.6)
            level_2 = rng.choice([level_1, rng.betavariate(0.6, 0.6)])
            row = list()
            for level, num_replicates in [(level_1, num_replicates_1),
                                          (level_2, num_replicates_2)]:
                inc = list()
                skip = list()
                for _ in range(num_replicates):
                    total = rng.uniform(0, 2 * depth)
                    noisy = min(max(rng.gauss(level, 0.05), 0), 1)
                    inc.append(int(total * noisy))
                    skip.append(int(total * (1 - noisy)))

                row.append(','.join(map(str, inc)))
                row.append(','.join(map(str, skip)))

            row.extend([rng.randint(100, 300), 100])
            rows.append(row)

        return rows

    def test(self):
        legacy_dir = self._run_with_arguments('out_legacy', ['--legacy-stats'])
        new_dir = self._run_with_arguments('out_new', ['--tstat', '3'])
        new_1_dir = self._run_with_arguments('out_new_1', ['--tstat', '1'])
        num_p_values = 0
        for event_type in EVENT_TYPES:
            for count_type in COUNT_TYPES:
                name = '{}.MATS.{}.txt'.format(event_type, count_type)
                num_p_values += self._compare(os.path.join(legacy_dir, name),
                                              os.path.join(new_dir, name))
                # The number of threads does not matter
                self.assertEqual(self._read(os.path.join(new_dir, name)),
                                 self._read(os.path.join(new_1_dir, name)))

        self.assertGreater(num_p_values, 200)

    def test_statoff(self):
        legacy_dir = self._run_with_arguments('out_legacy_statoff',
                                              ['--legacy-stats', '--statoff'])
        new_dir = self._run_with_arguments('out_new_statoff', ['--statoff'])
        for event_type in EVENT_TYPES:
            for count_type in COUNT_TYPES:
                name = '{}.MATS.{}.txt'.format(event_type, count_type)
                self.assertEqual(self._read(os.path.join(legacy_dir, name)),
                                 self._read(os.path.join(new_dir, name)))

    def _read(self, path):
        with open(path, 'rt') as handle:
            return handle.read()

    def _compare(self, legacy_path, new_path):
        """Returns the number of p-values that are not 0 or 1"""
        parse = output_parser.parse_tab_separated_value_file
        legacy_header, legacy_rows, error = parse(legacy_path)
        self.assertFalse(error)
        new_header, new_rows, error = parse(new_path)
        self.assertFalse(error)
        self.assertEqual(legacy_header, new_header)
        self.assertIn('some_count', new_header)
        self.assertEqual(len(legacy_rows), len(new_rows))
        num_p_values = 0
        for legacy_row, new_row in zip(legacy_rows, new_rows):
            for name, legacy_value in legacy_row.items():
                if name not in ['PValue', 'FDR']:
                    self.assertEqual(legacy_value, new_row[name])
                    continue

                legacy_float = float(legacy_value)
                self.assertLessEqual(abs(legacy_float - float(new_row[name])),
                                     4e-4 * legacy_float)
                if name == 'PValue' and 0 < legacy_float < 1:
                    num_p_values += 1

        return num_p_values

    def _check_results(self):
        self._check_no_error_results()


class BadInputTest(FastStatsBaseTest):
    """A failure in the statistical model is reported"""
    def _sub_dir(self):
        return 'bad_input'

    def setUp(self):
        super().setUp()
        # Sample 1 has 2 inclusion counts but 1 skipping count
        self._write_input('SE', 'JC', [['5,6', '7', '1,2', '3,4', 200, 100]])

    def test(self):
        self._run_with_arguments('out', list())

    def _check_results(self):
        self.assertNotEqual(self._rmats_return_code, 0)
        with open(self._get_stderr_file_name(), 'rt') as err_handle:
            self.assertIn('ERROR: exit code', err_handle.read())


if __name__ == '__main__':
    unittest.main(verbosity=2)
