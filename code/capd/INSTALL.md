# Building CAPD for this check

- CAPD 6.1.0 (development `master`), https://github.com/CAPDGroup/CAPD, commit `99f53fd7a6fb9087c9f83f7e1ce15c2fbcc138bb` (2026-12-16).
  The last tag there was v6.0.0; `master` was used because it contains later fixes to the curve time derivative, the L-infinity operator norm and interval `sin`.
- Interval backend: filib (bundled), `native_directed` rounding. Multiprecision is not needed.
- If Boost or the compiler is in a nonstandard place, add `-DBOOST_ROOT=...` or `-DCMAKE_CXX_COMPILER=...`.
- Used here: g++ 13.3.0 on x86-64 Linux, cmake 4.5.1, make 4.4.1, boost 1.85.0. Boost is needed only for CAPD's own tests.

```bash
git clone https://github.com/CAPDGroup/CAPD.git src
cd src && git checkout 99f53fd7a6fb9087c9f83f7e1ce15c2fbcc138bb && cd ..
mkdir build && cd build
cmake ../src -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=$HOME/opt/capd/install -DCAPD_BUILD_TESTS=ON
make -j4 && ctest -j4      # 45/45 tests passed on our build
make install
```
