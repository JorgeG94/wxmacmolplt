#pragma once
#include <cstdint>
#include <vector>

// Writes 8-bit RGBA as PNG (stored deflate blocks; no zlib needed).
bool WritePng(const char *path, const uint8_t *rgba, uint32_t width, uint32_t height);
