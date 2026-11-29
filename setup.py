#(c) 2016-2019 by Authors
#This file is a part of HuskyAsm (derived from Flye 2.9.7)
#Released under the BSD-3-Clause license (see LICENSE file)

import os
import shutil
import stat
import subprocess
import sys

from setuptools import setup
from setuptools.command.build_py import build_py as SetuptoolsBuildPy
from setuptools.command.install_scripts import install_scripts as SetuptoolsInstallScripts
from setuptools.dist import Distribution

try:
    from setuptools.command.bdist_wheel import bdist_wheel as _bdist_wheel
except ImportError:
    try:
        from wheel.bdist_wheel import bdist_wheel as _bdist_wheel
    except ImportError:
        _bdist_wheel = None

script_dir = os.path.dirname(os.path.realpath(__file__))
if script_dir != os.getcwd():
    os.chdir(script_dir)

_ver_ns = {}
with open(os.path.join(script_dir, "huskyasm", "__version__.py"), "r", encoding="utf-8") as _vf:
    exec(_vf.read(), _ver_ns)
__version__ = _ver_ns["__version__"]

BIN_FILES = ["huskyasm-modules", "huskyasm-minimap2", "huskyasm-samtools"]


def _build_native_binaries():
    bin_dir = os.path.join(script_dir, "bin")
    if all(os.path.isfile(os.path.join(bin_dir, f)) for f in BIN_FILES):
        return
    make_exe = shutil.which("make")
    if not make_exe:
        sys.exit("ERROR: 'make' command is unavailable")
    threads = os.environ.get("HUSKYASM_BUILD_THREADS") or str(max(1, min(8, os.cpu_count() or 4)))
    try:
        subprocess.check_call([make_exe, f"THREADS={threads}"], cwd=script_dir)
    except subprocess.CalledProcessError as e:
        sys.exit("Compilation error: {0}".format(e))


class BinaryDistribution(Distribution):
    def has_ext_modules(self):
        return True


class MakeBuildPy(SetuptoolsBuildPy):
    def run(self):
        _build_native_binaries()
        super().run()
        pkg_bin_dir = os.path.join(self.build_lib, "huskyasm", "_bin")
        os.makedirs(pkg_bin_dir, exist_ok=True)
        src_bin_dir = os.path.join(script_dir, "bin")
        for fname in BIN_FILES:
            src = os.path.join(src_bin_dir, fname)
            if not os.path.isfile(src):
                sys.exit("Error: binary not found: " + src)
            dst = os.path.join(pkg_bin_dir, fname)
            shutil.copy2(src, dst)
            mode = os.stat(dst).st_mode
            os.chmod(dst, mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


class InstallNativeScripts(SetuptoolsInstallScripts):
    def run(self):
        _build_native_binaries()
        super().run()
        os.makedirs(self.install_dir, exist_ok=True)
        src_bin_dir = os.path.join(script_dir, "bin")
        for fname in BIN_FILES:
            src = os.path.join(src_bin_dir, fname)
            if not os.path.isfile(src):
                sys.exit("Error: binary not found: " + src)
            dst = os.path.join(self.install_dir, fname)
            shutil.copy2(src, dst)
            mode = os.stat(dst).st_mode
            os.chmod(dst, mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


cmdclass = {
    "build_py": MakeBuildPy,
    "install_scripts": InstallNativeScripts,
}

if _bdist_wheel is not None:
    class PlatformBdistWheel(_bdist_wheel):
        def finalize_options(self):
            super().finalize_options()
            self.root_is_pure = False

        def get_tag(self):
            _, _, plat = super().get_tag()
            return "py3", "none", plat

    cmdclass["bdist_wheel"] = PlatformBdistWheel


setup(
    name="huskyasm",
    version=__version__,
    description="HuskyAsm: ARM64-optimized Flye 2.9.7 long-read assembler with advisory memory-budget scheduling",
    url="https://github.com/kairyu-compute/huskyasm",
    author="Mikhail Kolmogorov (upstream Flye); Kairyu Compute (HuskyAsm)",
    license="BSD-3-Clause",
    packages=[
        "huskyasm",
        "huskyasm.assembly",
        "huskyasm.config",
        "huskyasm.polishing",
        "huskyasm.utils",
        "huskyasm.repeat_graph",
        "huskyasm.short_plasmids",
        "huskyasm.trestle",
        "huskyasm.tests",
    ],
    package_data={
        "huskyasm": ["config/bin_cfg/*", "tests/data/*", "_bin/*"],
    },
    entry_points={"console_scripts": ["huskyasm = huskyasm.main:main"]},
    distclass=BinaryDistribution,
    cmdclass=cmdclass,
)
