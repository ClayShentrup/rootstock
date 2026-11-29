// SPDX-License-Identifier: AGPL-3.0-or-later
// Every header compiles on its own (each is included first in its own translation unit by CMake), and together.
#include <rootstock/dsp.h>
int main() { return rootstock::kVersionMajor == 0 ? 0 : 1; }
