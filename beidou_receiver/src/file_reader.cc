#include "file_reader.h"
#include <cstdint>
#include <iostream>
#include <vector>

FileReader::FileReader(const std::string& filename)
    : file_(filename, std::ios::binary)
{
    if (!file_.is_open())
        {
            std::cerr << "Error: cannot open file " << filename << "\n";
        }
}

FileReader::~FileReader()
{
    if (file_.is_open())
        {
            file_.close();
        }
}

size_t FileReader::read(std::complex<float>* buffer, size_t num_samples)
{
    // Each complex sample is two int16_t values (I, Q)
    std::vector<int16_t> raw(num_samples * 2);
    file_.read(reinterpret_cast<char*>(raw.data()), num_samples * 2 * sizeof(int16_t));
    size_t bytes_read = file_.gcount();
    size_t samples_read = bytes_read / (2 * sizeof(int16_t));

    for (size_t i = 0; i < samples_read; i++)
        {
            buffer[i] = std::complex<float>(
                static_cast<float>(raw[2 * i]),
                static_cast<float>(raw[2 * i + 1]));
        }
    return samples_read;
}
