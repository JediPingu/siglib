#include "frequency_finding.h"
#include "wave_properties.h"

int main(void) {
  std::vector<double> x = {1, 2, 1, 2, 1, 2, 1, 2, 1, 2};
  correct_dc(x); // Removes DC component from the signal "x"
}
