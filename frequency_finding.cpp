#include "frequency_finding.h"

static int sample_rate = 44100;

void set_sample_rate(int new_sample_rate) { sample_rate = new_sample_rate; }
int get_sample_rate() { return sample_rate; }

double yin_frequency_finder(std::vector<double> &samples, double threshold) {
  if (samples.empty())
    return -1.0;

  int n = samples.size();
  int tau_max = n / 2;
  std::vector<double> diff(tau_max, 0.0);

  for (int tau = 1; tau < tau_max; tau++) {
    for (int i = 0; i < tau_max; i++) {
      double delta = samples[i] - samples[i + tau];
      diff[tau] += delta * delta;
    }
  }

  diff[0] = 1.0;
  double running_sum = 0.0;
  for (int tau = 1; tau < tau_max; tau++) {
    running_sum += diff[tau];
    diff[tau] *= (tau / running_sum);
  }

  int best_delay = -1;
  for (int i = 1; i < tau_max; i++) {
    if (diff[i] < threshold) {
      int min_delay = i;
      while (i + 1 < tau_max && diff[i + 1] < diff[i]) {
        i++;
        min_delay = i;
      }
      best_delay = min_delay;
      break;
    }
  }

  if (best_delay != -1) {
    if (best_delay > 0 && best_delay < tau_max - 1) {
      double s0 = diff[best_delay - 1];
      double s1 = diff[best_delay];
      double s2 = diff[best_delay + 1];
      double change = (s2 - s0) / (2 * (2 * s1 - s2 - s0));
      return (double)sample_rate / (best_delay + change);
    }
    return (double)sample_rate /
           best_delay; // fundamental frequency : sample rate/period samples
  }

  return -1.0;
}

static void fft_recursive(std::vector<std::complex<double>> &data) {
  int n = data.size();
  if (n <= 1)
    return;

  std::vector<std::complex<double>> even(n / 2), odd(n / 2);
  for (int i = 0; i < n / 2; ++i) {
    even[i] = data[2 * i];
    odd[i] = data[2 * i + 1];
  }

  fft_recursive(even);
  fft_recursive(odd);

  for (int k = 0; k < n / 2; ++k) {
    std::complex<double> t = std::polar(1.0, -2 * M_PI * k / n) * odd[k];
    data[k] = even[k] + t;
    data[k + n / 2] = even[k] - t;
  }
}

std::vector<std::complex<double>>
fast_fourier_transform(std::vector<double> samples) {
  int n = 1;
  while (n < samples.size())
    n <<= 1;

  std::vector<std::complex<double>> data(n, 0.0);
  for (size_t i = 0; i < samples.size(); ++i)
    data[i] = samples[i];

  fft_recursive(data);
  return data;
}

static double hz_to_mel(double hz) {
  return 2595.0 * std::log10(1.0 + hz / 700.0);
}
static double mel_to_hz(double mel) {
  return 700.0 * (std::pow(10.0, mel / 2595.0) - 1.0);
}

std::vector<double> mel_power_spectrum(const std::vector<double> &samples,
                                       int n_mels) {
  auto fft_data = fast_fourier_transform(samples);
  int n_fft = fft_data.size();

  int n_freq_bins = n_fft / 2;
  std::vector<double> power_spectrum(n_freq_bins);
  for (int i = 0; i < n_freq_bins; ++i) {
    power_spectrum[i] = std::norm(fft_data[i]);
  }

  std::vector<double> mel_bins(n_mels, 0.0);
  double min_mel = hz_to_mel(0.0);
  double max_mel = hz_to_mel(sample_rate / 2.0);
  double mel_step = (max_mel - min_mel) / (n_mels + 1);

  std::vector<double> mel_points(n_mels + 2);
  for (int i = 0; i < n_mels + 2; ++i) {
    mel_points[i] = mel_to_hz(min_mel + i * mel_step);
  }

  std::vector<int> bin_points(n_mels + 2);
  for (int i = 0; i < n_mels + 2; ++i) {
    bin_points[i] = static_cast<int>(mel_points[i] * n_fft / sample_rate);
  }

  for (int m = 1; m <= n_mels; ++m) {
    for (int k = bin_points[m - 1]; k < bin_points[m + 1]; ++k) {
      if (k >= n_freq_bins)
        break;
      double weight = 0.0;
      if (k < bin_points[m]) {
        weight = (k - bin_points[m - 1]) /
                 (double)(bin_points[m] - bin_points[m - 1]);
      } else {
        weight = (bin_points[m + 1] - k) /
                 (double)(bin_points[m + 1] - bin_points[m]);
      }
      mel_bins[m - 1] += power_spectrum[k] * weight;
    }
  }

  return mel_bins;
}

std::vector<double> power_spectrum(const std::vector<double> &samples) {
  auto fft_output = fast_fourier_transform(samples);
  std::vector<double> spec;
  for (const auto &c : fft_output) {
    spec.push_back(std::norm(c));
  }
  return spec;
}
