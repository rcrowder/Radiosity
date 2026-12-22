#pragma once

namespace Ppm {
// Write w×h RGB bytes, top row first, as a binary PPM file.
// Returns false, with a message on stderr, if the file cannot be written.
bool write(const char* filename, int w, int h, const unsigned char* rgb);
}
