# Third-Party Notices for HuskyAsm

HuskyAsm (`0.1.0rc1`) is an ARM64-optimized derivative of `Flye 2.9.7` (commit `f52d39b967441e4b6572d94878b84505f17edb90`, `https://github.com/mikolmogorov/Flye`), distributed under the `BSD-3-Clause` license (see `LICENSE`).

All upstream copyright notices and license texts are preserved. No GPL, AGPL, or LGPL source code or runtime dependencies are included.

## Bundled and Linked Components

| Component | Path or Dependency | License | Copyright / Attribution |
| :--- | :--- | :--- | :--- |
| Flye (`2.9.7`) | `huskyasm/`, `src/` | BSD-3-Clause | Copyright (c) 2016, The Regents of the University of California (Mikhail Kolmogorov, Jeffrey Yuan, Yu Lin, Evgeny Polevikov) |
| minimap2 (patched for `--secondary-seq`) | `lib/minimap2/` | MIT | Copyright (c) 2018- Dana-Farber Cancer Institute; 2017-2018 Broad Institute, Inc. (Heng Li) |
| sse2neon (`emmintrin.h`) | `lib/minimap2/sse2neon/` | MIT | John W. Ratcliff and sse2neon contributors |
| samtools (`1.9`) | `lib/samtools-1.9/` | MIT/Expat | Copyright (c) 2008-2018 Genome Research Ltd. and contributors |
| HTSlib (`1.9`, bundled in samtools) | `lib/samtools-1.9/htslib-1.9/` | MIT/Expat (`cram/`: Modified BSD-3-Clause) | Copyright (c) 2012-2018 Genome Research Ltd. |
| LZ4 (bundled in samtools) | `lib/samtools-1.9/lz4/` | BSD-2-Clause | Copyright (c) 2011-2016 Yann Collet |
| libcuckoo | `lib/libcuckoo/` | Apache-2.0 | Copyright (c) 2013 Carnegie Mellon University and Intel Corporation |
| interval_tree | `lib/interval_tree/` | MIT | Copyright (c) 2011 Erik Garrison |
| LEMON | `lib/lemon/` | BSL-1.0 | Copyright (c) 2003-2012 Egervary Combinatorial Optimization Research Group (EGRES) |
| Edlib | `src/sequence/edlib.{h,cpp}` | MIT | Copyright (c) Martin Sosic |
| getRSS / memory_info | `src/common/memory_info.h` | CC-BY-3.0 | David Robert Nadeau (`NadeauSoftware.com`) |
| six | `huskyasm/six.py` | MIT | Copyright (c) 2010-2018 Benjamin Peterson |
| bytes2human | `huskyasm/utils/bytes2human.py` | MIT | Giampaolo Rodola |
| libdeflate (optional dynamic/system link) | system / Homebrew `libdeflate` | MIT | Copyright (c) 2016 Eric Biggers |

## Notes

1. `lib/samtools-1.9/m4/ax_with_curses.m4` is an Autoconf build-time macro covered by the GNU Autoconf Exception and is disabled in HuskyAsm builds via `--without-curses`.
2. When `libdeflate` is not installed on the build host, HuskyAsm automatically falls back to standard `zlib` (`zlib` license) without build errors.
3. Full license texts for vendored libraries remain verbatim in their respective `lib/*` subdirectories and in top-level `LICENSE`.
