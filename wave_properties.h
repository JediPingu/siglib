#include "math.h"
#include <algorithm>
#include <iostream>

#define PI 3.141592653589793


double get_dc_component(std::vector<double> samples);
void correct_dc(std::vector<double>& samples);
double rms_amplitude(std::vector<double> samples);
double get_amplitude(std::vector<double> samples);
std::vector<double> rms_amplitude_windowed(std::vector<double> samples, int window_size);
