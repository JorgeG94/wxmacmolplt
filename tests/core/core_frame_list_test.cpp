/*
 * Pins how a MoleculeData keeps its frames: where AddFrame and LocateNewFrame
 * insert, which frame DeleteFrame makes current, how the current frame and its
 * 1-based number move, and that a Frame keeps its address while others come and
 * go. Run under ASan/LSan to see that every frame is released.
 */

#include "Frame.h"
#include "MoleculeData.h"

#include <cstdio>
#include <string>
#include <vector>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

/// The frames in order.
static std::vector<const Frame *> Frames(MoleculeData & data) {
	std::vector<const Frame *> result;
	for (long i = 0; i < data.GetNumFrames(); i++) result.push_back(data.GetFrame(i));
	return result;
}

/// Each frame is tagged with its energy.
static std::vector<int> Tags(MoleculeData & data) {
	std::vector<int> result;
	for (const Frame * f : Frames(data)) result.push_back(static_cast<int>(f->GetEnergy()));
	return result;
}

/// The frame order, the current number, the tag of the current frame and the count.
static void Expect(MoleculeData & data, const std::vector<int> & tags, long number,
				   int currentTag, const std::string & what) {
	const bool ok = Tags(data) == tags && data.GetNumFrames() == static_cast<long>(tags.size()) &&
		data.GetCurrentFrame() == number &&
		static_cast<int>(data.GetCurrentFramePtr()->GetEnergy()) == currentTag;
	Check(ok, what);
	if (ok) return;
	std::printf("      got frames");
	for (int tag : Tags(data)) std::printf(" %d", tag);
	std::printf("; number %ld, current %g, count %ld\n", data.GetCurrentFrame(),
				data.GetCurrentFramePtr()->GetEnergy(), data.GetNumFrames());
}

static Frame * Add(MoleculeData & data, int tag) {
	Frame * f = data.AddFrame(0, 0);
	f->SetEnergy(static_cast<double>(tag));
	return f;
}

static void TestAddAndSelect() {
	MoleculeData data(nullptr);
	Frame * first = data.GetCurrentFramePtr();
	first->SetEnergy(1.0);
	Expect(data, {1}, 1, 1, "a new molecule has one current frame");
	data.DeleteFrame();
	Expect(data, {1}, 1, 1, "the only frame cannot be deleted");

	Frame * two = Add(data, 2);
	Frame * three = Add(data, 3);
	Expect(data, {1, 2, 3}, 3, 3, "AddFrame appends and makes the new frame current");
	Check(data.GetCurrentFramePtr() == three, "AddFrame returns the current frame");

	data.SetCurrentFrame(1);
	Add(data, 4);
	Expect(data, {1, 4, 2, 3}, 2, 4, "AddFrame inserts after the current frame");
	Check(Frames(data)[0] == first && Frames(data)[2] == two && Frames(data)[3] == three,
		  "frames keep their addresses");

	data.SetCurrentFrame(3);
	Expect(data, {1, 4, 2, 3}, 3, 2, "SetCurrentFrame forwards");
	data.SetCurrentFrame(2);
	Expect(data, {1, 4, 2, 3}, 2, 4, "SetCurrentFrame backwards");
	data.SetCurrentFrame(0);
	data.SetCurrentFrame(-3);
	data.SetCurrentFrame(5);
	Expect(data, {1, 4, 2, 3}, 2, 4, "SetCurrentFrame ignores a number out of range");
}

static void TestDelete() {
	MoleculeData data(nullptr);
	data.GetCurrentFramePtr()->SetEnergy(1.0);
	for (int tag = 2; tag <= 5; tag++) Add(data, tag);

	data.SetCurrentFrame(1);
	data.DeleteFrame();
	Expect(data, {2, 3, 4, 5}, 1, 2, "deleting the first frame makes the next one current");
	data.SetCurrentFrame(2);
	data.DeleteFrame();
	Expect(data, {2, 4, 5}, 2, 4, "deleting a middle frame makes the next one current");
	data.SetCurrentFrame(3);
	data.DeleteFrame();
	Expect(data, {2, 4}, 2, 4, "deleting the last frame makes the previous one current");
	data.DeleteFrame();
	Expect(data, {2}, 1, 2, "deleting down to one frame");
	data.DeleteFrame();
	Expect(data, {2}, 1, 2, "the last remaining frame stays");
}

static Frame * Locate(MoleculeData & data, float position, int tag) {
	Frame * f = data.LocateNewFrame(position);
	if (f) f->SetEnergy(static_cast<double>(tag));
	return f;
}

static void TestLocate() {
	MoleculeData data(nullptr);
	data.GetCurrentFramePtr()->SetEnergy(10.0);	//at position 0

	Frame * f = Locate(data, 2.0f, 12);
	Expect(data, {10, 12}, 2, 12, "a later position is appended");
	Check(f && f->GetTime() == 2.0f, "the new frame has the position as its time");
	Locate(data, -2.0f, 8);
	Expect(data, {8, 10, 12}, 1, 8, "an earlier position goes to the front");
	Locate(data, 1.0f, 11);
	Expect(data, {8, 10, 11, 12}, 3, 11, "a position between, searching forwards");
	data.SetCurrentFrame(4);
	Locate(data, -1.0f, 9);
	Expect(data, {8, 9, 10, 11, 12}, 2, 9, "a position between, searching backwards");
	Locate(data, 5.0f, 15);
	Expect(data, {8, 9, 10, 11, 12, 15}, 6, 15, "appending past several frames");
	Locate(data, -5.0f, 5);
	Expect(data, {5, 8, 9, 10, 11, 12, 15}, 1, 5, "prepending past several frames");

	data.SetCurrentFrame(4);
	Check(!data.LocateNewFrame(0.0f), "the position of the current frame is a duplicate");
	Check(!data.LocateNewFrame(-5.0f), "a duplicate found searching backwards");
	Check(!data.LocateNewFrame(5.0f), "a duplicate found searching forwards");
	Expect(data, {5, 8, 9, 10, 11, 12, 15}, 4, 10, "a duplicate changes nothing");

	//The search starts at the current frame and assumes the times are in order.
	Add(data, 99);	//time 0, after the frame at time 0
	data.SetCurrentFrame(7);
	Locate(data, 0.5f, 77);
	Expect(data, {5, 8, 9, 10, 99, 77, 11, 12, 15}, 6, 77, "searching back over a frame out of order");
}

static void TestAdvanceAndReplace() {
	MoleculeData data(nullptr);
	data.GetCurrentFramePtr()->SetEnergy(1.0);
	Add(data, 2);
	Add(data, 3);

	//AdvanceFrame moves the current frame and leaves the number alone. Writing
	//every frame to a GAMESS deck uses it, so this is what the user is left with
	//afterwards. Pinned as it is, not because it is wanted.
	data.SetCurrentFrame(1);
	data.AdvanceFrame();
	Expect(data, {1, 2, 3}, 1, 2, "AdvanceFrame keeps the number");
	data.AdvanceFrame();
	data.AdvanceFrame();
	Expect(data, {1, 2, 3}, 1, 3, "AdvanceFrame stops at the last frame");
	data.SetCurrentFrame(1);
	Expect(data, {1, 2, 3}, 1, 3, "selecting the current number does not move");
	data.SetCurrentFrame(2);
	Expect(data, {1, 2, 3}, 2, 3, "selecting a later number stops at the last frame");
	data.SetCurrentFrame(1);
	Expect(data, {1, 2, 3}, 1, 1, "selecting an earlier number starts from the first frame");

	data.AdvanceFrame();
	data.DeleteFrame();
	Expect(data, {1, 3}, 1, 3, "deleting after AdvanceFrame removes the current frame");
	data.DeleteFrame();
	Expect(data, {1}, 0, 1, "deleting the last frame then lowers the number");
}

static void TestReplace() {
	MoleculeData data(nullptr);
	data.GetCurrentFramePtr()->SetEnergy(1.0);
	Add(data, 2);
	Add(data, 3);

	for (long number = 1; number <= 3; number++) {
		MoleculeData source(nullptr);
		Frame * incoming = source.GetCurrentFramePtr();
		const int tag = 10 + static_cast<int>(number);
		incoming->SetEnergy(static_cast<double>(tag));
		data.SetCurrentFrame(number);
		data.ReplaceCurrentFrame(source);
		Check(data.GetCurrentFramePtr() == incoming && data.GetCurrentFrame() == number &&
			  data.GetNumFrames() == 3, "ReplaceCurrentFrame takes the other molecule's frame");
	}
	data.SetCurrentFrame(1);
	Expect(data, {11, 12, 13}, 1, 11, "the replaced frames are in place");
}

int main() {
	TestAddAndSelect();
	TestDelete();
	TestLocate();
	TestAdvanceAndReplace();
	TestReplace();
	if (gFailures) std::printf("%d failures\n", gFailures);
	return gFailures ? 1 : 0;
}
