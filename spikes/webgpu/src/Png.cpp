#include "Png.h"
#include <algorithm>
#include <cstdio>

namespace {
uint32_t crcTable[256];
bool crcInit = false;
uint32_t crc32(uint32_t crc, const uint8_t *p, size_t n) {
	if (!crcInit) {
		for (uint32_t i = 0; i < 256; ++i) {
			uint32_t c = i;
			for (int k = 0; k < 8; ++k) c = (c & 1) ? 0xEDB88320u ^ (c >> 1) : c >> 1;
			crcTable[i] = c;
		}
		crcInit = true;
	}
	crc = ~crc;
	while (n--) crc = crcTable[(crc ^ *p++) & 0xFF] ^ (crc >> 8);
	return ~crc;
}
void be32(std::vector<uint8_t> &v, uint32_t x) {
	for (int s = 24; s >= 0; s -= 8) v.push_back(uint8_t(x >> s));
}
void chunk(FILE *f, const char *type, const std::vector<uint8_t> &data) {
	std::vector<uint8_t> b;
	be32(b, uint32_t(data.size()));
	b.insert(b.end(), type, type + 4);
	b.insert(b.end(), data.begin(), data.end());
	uint32_t c = crc32(0, b.data() + 4, b.size() - 4);
	be32(b, c);
	fwrite(b.data(), 1, b.size(), f);
}
}

bool WritePng(const char *path, const uint8_t *rgba, uint32_t w, uint32_t h) {
	FILE *f = fopen(path, "wb");
	if (!f) return false;
	static const uint8_t sig[8] = {0x89, 'P', 'N', 'G', 0x0D, 0x0A, 0x1A, 0x0A};
	fwrite(sig, 1, 8, f);
	std::vector<uint8_t> ihdr;
	be32(ihdr, w); be32(ihdr, h);
	ihdr.push_back(8); ihdr.push_back(6); ihdr.push_back(0); ihdr.push_back(0); ihdr.push_back(0);
	chunk(f, "IHDR", ihdr);

	// Raw scanlines with filter byte 0, wrapped in stored deflate blocks.
	std::vector<uint8_t> raw;
	raw.reserve(size_t(h) * (size_t(w) * 4 + 1));
	for (uint32_t y = 0; y < h; ++y) {
		raw.push_back(0);
		raw.insert(raw.end(), rgba + size_t(y) * w * 4, rgba + size_t(y + 1) * w * 4);
	}
	std::vector<uint8_t> z = {0x78, 0x01};
	size_t pos = 0;
	do {
		size_t n = std::min<size_t>(65535, raw.size() - pos);
		bool last = pos + n == raw.size();
		z.push_back(last ? 1 : 0);
		z.push_back(uint8_t(n)); z.push_back(uint8_t(n >> 8));
		z.push_back(uint8_t(~n)); z.push_back(uint8_t((~n) >> 8));
		z.insert(z.end(), raw.begin() + pos, raw.begin() + pos + n);
		pos += n;
	} while (pos < raw.size());
	uint32_t a = 1, b = 0;
	for (uint8_t c : raw) { a = (a + c) % 65521; b = (b + a) % 65521; }
	be32(z, (b << 16) | a);
	chunk(f, "IDAT", z);
	chunk(f, "IEND", {});
	return fclose(f) == 0;
}
