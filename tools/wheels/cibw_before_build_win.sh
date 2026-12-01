set -xe


printenv

# # delvewheel is the equivalent of delocate/auditwheel for windows.
python -m pip install delvewheel wheel

# win_arm64: pkgconf carries out the role of pkg-config (rtools provides it on AMD64).
# Same pin as scipy's requirements/pkgconf.txt.
if [ "${TARGET_ARCH:-}" = "ARM64" ]; then
    python -m pip install pkgconf==2.5.1.post1
fi
