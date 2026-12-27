import os
import subprocess
import tempfile
from setuptools import setup
from setuptools import Extension
from Cython import __version__ as cython_version
from Cython.Build import cythonize
from Cython.Distutils import build_ext

bamtools_include = [os.path.abspath('../bamtools/include'),]
bamtools_lib = [os.path.abspath('../bamtools/lib'),]
source_pattern = 'rmatspipeline/%s.pyx'


def has_libdeflate():
    """Check if a program that uses libdeflate can be compiled and linked."""
    if os.environ.get('RMATS_NO_LIBDEFLATE'):
        return False

    program = """
    #include <libdeflate.h>
    int main() {
      libdeflate_decompressor* d = libdeflate_alloc_decompressor();
      libdeflate_free_decompressor(d);
      return libdeflate_crc32(0, 0, 0);
    }
    """
    compiler = os.environ.get('CXX', 'c++').split()
    flags = [flag for name in ['CPPFLAGS', 'CXXFLAGS', 'LDFLAGS']
             for flag in os.environ.get(name, '').split()]
    with tempfile.TemporaryDirectory() as temp_dir:
        source = os.path.join(temp_dir, 'check.cpp')
        with open(source, 'wt') as handle:
            handle.write(program)

        command = compiler + [source, '-o', os.path.join(temp_dir, 'check')]
        command += flags + ['-ldeflate']
        try:
            result = subprocess.run(command, stdout=subprocess.DEVNULL,
                                    stderr=subprocess.DEVNULL)
        except OSError:
            return False

    return result.returncode == 0


# libdeflate is optional. It makes reading BAM files faster.
libraries = ['m', 'stdc++', 'bamtools', 'z']
libdeflate_args = list()
if has_libdeflate():
    print('using libdeflate to read BAM files')
    libraries.append('deflate')
    libdeflate_args.append('-DRMATS_USE_LIBDEFLATE')
else:
    print('libdeflate not found: using zlib to read BAM files')

asevent_ext = [
    Extension('rmats.rmatspipeline', sources=[source_pattern % "rmatspipeline"],
              include_dirs=bamtools_include,
              depends=['rmatspipeline/bam_reader.h', 'rmatspipeline/tcx.h'],
              libraries=libraries,
              library_dirs=bamtools_lib,
              extra_compile_args = ['-O3', '-funroll-loops',
                                    '-std=c++11', '-fopenmp',
                                    '-D__STDC_CONSTANT_MACROS',
                                    '-D__STDC_LIMIT_MACROS', '-w',
                                    '-Wl,-static',] + libdeflate_args,
              extra_link_args=['-lbamtools', '-lm', '-std=c++11',
                               '-lz', '-fopenmp',],
              language="c++",
              )
    ]

# https://cython.readthedocs.io/en/latest/src/userguide/migrating_to_cy30.html#exception-values-and-noexcept
compiler_directives = dict()
if cython_version.startswith('3'):
    compiler_directives['legacy_implicit_noexcept'] = True

setup(
    name = 'rmats.rmatspipeline',
    ext_modules = cythonize(asevent_ext, compiler_directives=compiler_directives),
    cmdclass = {'build_ext': build_ext},
)
