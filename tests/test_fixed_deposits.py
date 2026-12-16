"""Check the emulated ray accumulator across exponent and limb boundaries."""
from pathlib import Path
import shutil
import subprocess

import pytest


def test_fixed_deposits(tmp_path):
    """One scaled float rounds exactly in double precision before the integer split."""
    compiler = shutil.which("g++")
    if not compiler:
        pytest.skip("The native accumulator check needs g++")
    source = Path(__file__).resolve().parents[1] / "native" / "src"
    program = tmp_path / "deposits.cpp"
    program.write_text(r"""// Check individual deposits without exporting a test ABI.
#define AUR_EMU
#include "aur_cuda.cu"

int main() {
    for (unsigned sign : {0u, 1u}) {
        for (unsigned exponent = 0; exponent < 256; ++exponent) {
            for (unsigned mantissa : {0u, 1u, 0x3fffffu, 0x400000u, 0x7fffffu}) {
                unsigned bits = (sign << 31) | (exponent << 23) | mantissa;
                float value;
                std::memcpy(&value, &bits, sizeof(value));
                for (int shift = -26; shift <= 102; ++shift) {
                    const int scale = shift + 150 - (int)std::max(exponent, 1u);
                    unsigned long long acc[3] = {};
                    const bool invalid = exponent == 255 || shift > 101;
                    int refused = fix_add(acc, value, scale, 101);
                    double expected = invalid ? 0. : std::round(std::ldexp((double)value, scale));
                    if (refused != invalid || fix_value(acc, 0) != expected) {
                        std::fprintf(stderr, "bits=%08x shift=%d\n", bits, shift);
                        return 1;
                    }
                }
            }
        }
    }
}
""")
    exe = tmp_path / "deposits"
    subprocess.run([compiler, "-std=c++17", "-pthread", "-I", str(source),
                    str(program), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)
