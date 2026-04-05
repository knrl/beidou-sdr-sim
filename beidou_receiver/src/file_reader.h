#ifndef FILE_READER_H
#define FILE_READER_H

#include <complex>
#include <cstddef>
#include <fstream>
#include <string>

class FileReader
{
public:
    explicit FileReader(const std::string& filename);
    ~FileReader();

    // Read interleaved int16 I/Q samples, convert to complex<float>
    // Returns number of complex samples actually read
    size_t read(std::complex<float>* buffer, size_t num_samples);

    bool is_open() const { return file_.is_open(); }

private:
    std::ifstream file_;
};

#endif  // FILE_READER_H
