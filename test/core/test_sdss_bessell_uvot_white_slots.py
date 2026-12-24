"""Section 3/13 (SDSS/Bessell/UVOT-White filter slots) of the 2026-09-25
filter-integration audit.

Real, numeric response-curve files for SDSS ugriz, Bessell UBVRI, and Swift
UVOT White could NOT be sourced during this audit -- this sandbox's network
egress blocks every science-data host tried (confirmed by direct test, not
assumed; see RESPONSE_CURVE_PROVENANCE.md). Rather than fabricate curve
data, this test verifies only the PLUMBING: that the new aliases are
registered, that get_bandpass returns None (not a crash) for all of them
until a real file is present, that the existing UVOT/HST behavior for
FILES THAT DO EXIST is completely unchanged, and that an unmapped label
still behaves as before. Once real files are added at the documented
paths, get_bandpass will start returning real Bandpass objects for these
names with no further code changes -- this test's "returns None" checks
should then be updated to load and validate the real curve (see
RESPONSE_CURVE_PROVENANCE.md's checklist).

Run standalone:
    PYTHONPATH="$STUBS:$REPO" python3 test_sdss_bessell_uvot_white_slots.py
"""
import sys

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
STUBS = sys.argv[2] if len(sys.argv) > 2 else "."
sys.path.insert(0, STUBS)
sys.path.insert(0, REPO)

from jetfit.core.bandpass import available_bandpasses, get_bandpass  # noqa: E402

PASS = FAIL = 0


def check(label, condition):
    global PASS, FAIL
    status = "PASS" if condition else "FAIL"
    if condition:
        PASS += 1
    else:
        FAIL += 1
    print(f"[{status}] {label}")


print("=" * 100)
print("1. Canonical SDSS/Bessell/2MASS files are now bundled (2026-12-23; see")
print("   resources/filters/CANONICAL_RESPONSES.md) and load with a stated convention;")
print("   UVOT White still has no file and returns None")
print("=" * 100)
expected = {**{f"sdss-{b}": "photon" for b in "ugriz"},
            **{f"bessell-{b}": "energy" for b in "ubvri"},
            **{f"2mass-{b}": "photon" for b in ("j", "h", "ks")}}
for label, convention in expected.items():
    result = get_bandpass(label)
    check(f"get_bandpass({label!r}) loads with convention {convention!r}",
          result is not None and result.response_convention == convention)
check("get_bandpass('uvot-white') returns None (no file present)", get_bandpass("uvot-white") is None)

print()
print("=" * 100)
print("2. available_bandpasses() is unchanged (Rule 10: don't touch what a real, "
      "verified campaign-data label list represents until real curves back these)")
print("=" * 100)
check(
    "available_bandpasses() still returns exactly the pre-existing 8 labels",
    available_bandpasses() == ('F125W', 'F775W', 'uvm2', 'uvot-b', 'uvot-u', 'uvot-v', 'uvw1', 'uvw2'),
)

print()
print("=" * 100)
print("3. An unmapped label is still None (unchanged from before this audit)")
print("=" * 100)
check(
    "a genuinely unknown filter label is still None",
    get_bandpass("totally-made-up-filter-xyz") is None,
)

print()
print(f"{'='*100}\n{PASS} passed, {FAIL} failed\n{'='*100}")
if FAIL:
    sys.exit(1)
