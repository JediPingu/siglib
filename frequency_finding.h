#include <complex>
#include <iostream>

void set_sample_rate(int new_sample_rate);

double autocorrelation(std::vector<double> samples, int delay);

double yin_period_finder(std::vector<double> &samples,
                         double difference_threshold);

double frequency_cross_correlation(std::vector<double> samples,
                                   double frequency);

std::vector<std::complex<double>>
fast_fourier_transform(std::vector<double> samples);

std::vector<double> mel_power_spectrum(const std::vector<double> &samples,
                                       int n_mels);

std::vector<double> power_spectrum(const std::vector<double> &samples)
