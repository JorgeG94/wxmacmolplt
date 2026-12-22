/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

#ifndef __OrbitalSetList__
#define __OrbitalSetList__

#include "MyTypes.h"

#include <memory>
#include <utility>
#include <vector>

/// The orbital sets of a frame, in the order they were added. Owns them, and
/// keeps the same list as plain pointers for Frame::GetOrbitalSetVector. The two
/// stay in step because sets are added and removed only through this class.
class OrbitalSetList {
public:
	typedef std::vector<OrbitalRec *>::const_iterator const_iterator;

	/// Take ownership of a set and return it (non-owning). A null set is ignored.
	OrbitalRec * Append(std::unique_ptr<OrbitalRec> set) {
		OrbitalRec * result = set.get();
		if (result) {
			views.reserve(owned.size() + 1); //so that the two cannot get out of step
			owned.push_back(std::move(set));
			views.push_back(result);
		}
		return result;
	}
	/// Delete the set appended last; the list must not be empty.
	void RemoveLast() {
		views.pop_back();
		owned.pop_back();
	}
	void clear() {
		views.clear();
		owned.clear();
	}

	bool empty() const { return views.empty(); }
	size_t size() const { return views.size(); }
	/// Unchecked, like std::vector.
	OrbitalRec * operator[](size_t index) const { return views[index]; }
	const_iterator begin() const { return views.begin(); }
	const_iterator end() const { return views.end(); }
	const std::vector<OrbitalRec *> & View() const { return views; }

private:
	std::vector<std::unique_ptr<OrbitalRec>> owned;
	std::vector<OrbitalRec *> views;
};

#endif
