#ifndef MACMOLPLT_RENDEREDIMAGE_H
#define MACMOLPLT_RENDEREDIMAGE_H

#include <cstddef>
#include <vector>

/// An image a renderer drew offscreen.
struct RenderedImage {
	int width = 0;
	int height = 0;
	/// 4 bytes (red, green, blue, alpha) per pixel, the top row first. Empty
	/// when the renderer could not render at the requested size.
	std::vector<unsigned char> rgba;

	bool IsValid() const {
		return width > 0 && height > 0 &&
			   rgba.size() == static_cast<size_t>(width) * static_cast<size_t>(height) * 4;
	}
};

#endif
