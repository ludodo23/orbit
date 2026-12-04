# Orbit

Orbit is a header-only C++17 library for converting between orbital element sets and Cartesian state vectors.

| Asset | Preview |
| --- | --- |
| [Logo](assets/logo.png) | <img src="assets/logo.png" alt="Orbit logo" width="96"> |
| [Wordmark](assets/wordmark.png) | <img src="assets/wordmark.png" alt="Orbit wordmark" width="180"> |
| [Icon](assets/icon.png) | <img src="assets/icon.png" alt="Orbit icon" width="48"> |

## Usage

Add `include/` to your compiler's include path and include `orbital_elements.hpp`:

```cpp
#include "orbital_elements.hpp"

int main() {
    constexpr double mu_earth = 3.986004418e14; // m^3/s^2
    const orb::COE<double> elements{7e6, 0.01, 0.5, 1.0, 0.3, 0.0};
    const auto state = orb::coe_to_cart(elements, mu_earth);
}
```

## Generate the documentation

With Doxygen and Python available, run these commands from the repository root:

```sh
python -m pip install -r docs/requirements.txt
doxygen Doxyfile
python -m sphinx -W -b html docs build/docs/html
```

Open `build/docs/html/index.html` to view the generated site and C++ API reference.

## License

CeCILL-C: [official French text](LICENSE.fr) and [English translation](LICENSE.en).