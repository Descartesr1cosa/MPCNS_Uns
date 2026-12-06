# Run directory placement

New case directories live in the **sibling** `../Run/`, outside this Git checkout.
This tracked note remains here for compatibility with earlier documentation;
do not place new calculation data in this source directory. Typical workspace:

```
MPCNS_Uns/                   Git checkout, versioned source/tests/templates
MPCNS_Uns/build/             ignored build directory
Run/<case>/config.yml        copied from a versioned template
Run/<case>/geometry/         generated meshes and partitions
Run/<case>/solution/         fields, checkpoints, VTK and diagnostics
Run/<case>/logs/             run and analysis logs
```
The sibling Run directory is outside Git. Keep all original inputs and output
together for each run. Use `python -B` for repository Python scripts; new Earth
runners default to `MPCNS_Uns/build` and accept `--work ../Run/<case>` when run
from the repository. Legacy work under the sibling TEMP remains readable.
