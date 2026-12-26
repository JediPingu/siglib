#include "wave_properties.h"


double get_dc_component(std::vector<double> samples){
    double sum = 0;
    for (int i : samples){
        sum += i;
    }
    return sum/samples.size();
}

void correct_dc(std::vector<double>& samples){
    double dc = get_dc_component(samples);
    for (auto& x : samples){
        x -= dc;
    }
}

double get_amplitude(std::vector<double> samples){
    return rms_amplitude(samples)*sqrt(2);
}

double rms_amplitude(std::vector<double> samples){
    double sum = 0;
    int length = sizeof(samples)/sizeof(int);
    for (int i = 0; i < length; i++){
        sum += samples[i]*samples[i];
    }
    return sqrt(sum/length);
}

std::vector<double> rms_amplitude_windowed(std::vector<double> samples, int window_size){
    int sample_count = samples.size();

    int amplitude_count = sample_count/window_size;
    std::vector<double> amplitudes;
    for (int i = 0; i < amplitude_count; i++){
        double temp_amp = 0;
        for (int j = 0; j < window_size; j++){
            temp_amp += samples[i*window_size + j]*samples[i*window_size + j];
        }
        amplitudes.push_back(sqrt(temp_amp/window_size));
    }

    if (amplitude_count*window_size != sample_count){
        double temp=0;
        for (int k = amplitude_count*window_size; k < sample_count; k++){
            temp += samples[k]*samples[k];
        }
        amplitudes.push_back(sqrt(amplitudes[amplitude_count]/(sample_count-amplitude_count*window_size)));
    }
    return amplitudes;
}
