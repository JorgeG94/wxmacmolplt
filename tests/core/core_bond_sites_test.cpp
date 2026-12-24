/*
 * Checks the bonding sites the scene builder resolves for the builder's edit
 * mode: which sites an atom has, where they point, how they are drawn and the
 * pick ids they carry. Builds a methane-like carbon by hand. Also checks that
 * the coordination number, and so the open sites, follow the bond orders.
 *
 * Usage: core_bond_sites_test <MacMolPlt.Prefs.xml>
 */

#include "BondSites.h"
#include "Globals.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "Prefs.h"
#include "Progress.h"
#include "Scene.h"
#include "TestPrefs.h"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

class SceneBuilderTestAccess {
public:
	static mpAtom & Atom(Frame & frame, long i) {return frame.Atoms[i];}
};

static bool Near(float a, float b) {return std::fabs(a - b) < 1e-4f;}

static float Dot(const CPoint3D & a, const CPoint3D & b) {
	return a.x * b.x + a.y * b.y + a.z * b.z;
}

static std::vector<const SceneBondSite *> SitesOf(const Scene & scene, long atom) {
	std::vector<const SceneBondSite *> sites;
	for (const SceneBondSite & site : scene.bondSites) {
		if (site.atomIndex == atom) sites.push_back(&site);
	}
	return sites;
}

static short Coordination(Frame & frame, long i) {
	return SceneBuilderTestAccess::Atom(frame, i).GetCoordinationNumber();
}

static size_t NumSites(Frame & frame, long i) {
	return SceneBuilder::BondSiteDirections(frame, i).size();
}

/// Atoms of the given elements, apart along x, and no bonds.
static void Build(Frame & frame, const std::vector<int> & elements) {
	for (size_t i = 0; i < elements.size(); i++)
		frame.AddAtom(elements[i], CPoint3D(1.54f * static_cast<float>(i), 0.0f, 0.0f));
}

/// Drags atom 1 to the given distance from atom 0, as the builder does.
static void Drag(Frame & frame, float length, Progress * progress = nullptr) {
	frame.SetAtomPosition(1, CPoint3D(length, 0.0f, 0.0f));
	frame.SetAtomSelection(1, true);
	frame.SetBonds(gPreferences, true, progress, true);
}

class Cancel : public Progress {
protected:
	bool Report(int, const std::string &) override { return false; }
};

static void TestBondLength() {
	Frame frame(nullptr);
	Build(frame, {6, 6});
	Drag(frame, 1.54f);
	const CPoint3D along(1.0f, 0.0f, 0.0f);
	Check(frame.GetNumBonds() == 1 && NumSites(frame, 0) == 3 && NumSites(frame, 1) == 3,
		  "a C-C single bond leaves three sites on each carbon");

	Drag(frame, 1.33f);
	std::vector<BondSite> sites = SceneBuilder::BondSiteDirections(frame, 0);
	Check(frame.GetBondOrder(0) == BondOrder::kDoubleBond && Coordination(frame, 0) == 3 &&
			  Coordination(frame, 1) == 3,
		  "shortened to 1.33 the carbons are sp2");
	Check(sites.size() == 2 && NumSites(frame, 1) == 2 &&
			  Near(Dot(sites[0].direction, along), -0.5f) &&
			  Near(Dot(sites[1].direction, along), -0.5f) &&
			  Near(Dot(sites[0].direction, sites[1].direction), -0.5f),
		  "the two sp2 sites are 120 degrees from the bond and each other");

	Drag(frame, 1.20f);
	sites = SceneBuilder::BondSiteDirections(frame, 0);
	Check(frame.GetBondOrder(0) == BondOrder::kTripleBond && Coordination(frame, 0) == 2 &&
			  Coordination(frame, 1) == 2,
		  "shortened to 1.20 the carbons are sp");
	Check(sites.size() == 1 && NumSites(frame, 1) == 1 &&
			  Near(Dot(sites[0].direction, along), -1.0f),
		  "the sp site is opposite the bond");

	Cancel cancel;
	Drag(frame, 1.54f, &cancel);
	Check(frame.GetNumBonds() == 1 && frame.GetBondOrder(0) == BondOrder::kTripleBond &&
			  Coordination(frame, 0) == 2 && Coordination(frame, 1) == 2,
		  "a cancelled SetBonds changes nothing");
	Drag(frame, 1.54f);
	Check(Coordination(frame, 0) == 4 && Coordination(frame, 1) == 4 && NumSites(frame, 0) == 3,
		  "lengthened again the carbons are sp3");

	// Reading a file detects all bonds anew
	frame.SetAtomPosition(1, CPoint3D(1.33f, 0.0f, 0.0f));
	frame.SetBonds(gPreferences, false, nullptr, false);
	Check(Coordination(frame, 0) == 3 && Coordination(frame, 1) == 3, "a loaded C=C is sp2");
}

static void TestBondEdits() {
	Frame frame(nullptr);
	Build(frame, {6, 6});
	frame.AddBond(0, 1);
	frame.SetBondOrder(0, BondOrder::kDoubleBond);
	Check(Coordination(frame, 0) == 3 && Coordination(frame, 1) == 3, "set double: sp2");
	frame.SetBondOrder(0, BondOrder::kTripleBond);
	Check(Coordination(frame, 0) == 2 && Coordination(frame, 1) == 2, "set triple: sp");
	frame.SetBondOrder(0, BondOrder::kAromaticBond);
	Check(Coordination(frame, 0) == 3 && Coordination(frame, 1) == 3, "set aromatic: sp2");
	frame.SetBondOrder(0, BondOrder::kSingleBond);
	Check(Coordination(frame, 0) == 4 && Coordination(frame, 1) == 4, "set single: sp3");
	frame.SetBondOrder(0, BondOrder::kTripleBond);
	const bool wasSp = Coordination(frame, 0) == 2;
	frame.DeleteBond(0);
	Check(wasSp && Coordination(frame, 0) == 4 && Coordination(frame, 1) == 4,
		  "deleting the bond: sp3");
	frame.SetBondOrder(0, BondOrder::kDoubleBond);
	frame.SetBondOrder(-1, BondOrder::kDoubleBond);
	Check(frame.GetNumBonds() == 0, "setting the order of a bond that isn't there does nothing");

	// AddBond takes the atoms as they are: prototypes and files say what they are
	frame.AddBond(0, 1, BondOrder::kDoubleBond);
	Check(Coordination(frame, 0) == 4 && Coordination(frame, 1) == 4,
		  "AddBond leaves coordination alone");

	Frame moved(nullptr);
	Build(moved, {6, 6, 6});
	moved.AddBond(1, 0);
	moved.SetBondOrder(0, BondOrder::kDoubleBond);
	moved.ChangeBond(0, 2, 2);
	Check(Coordination(moved, 0) == 4 && Coordination(moved, 1) == 3 && Coordination(moved, 2) == 3,
		  "moving a double bond to another atom moves the sp2");

	Frame allene(nullptr);
	Build(allene, {6, 6, 6});
	allene.AddBond(0, 1);
	allene.AddBond(1, 2);
	allene.SetBondOrder(0, BondOrder::kDoubleBond);
	allene.SetBondOrder(1, BondOrder::kDoubleBond);
	Check(Coordination(allene, 0) == 3 && Coordination(allene, 1) == 2 &&
			  Coordination(allene, 2) == 3,
		  "C=C=C has an sp centre");

	Frame aromatic(nullptr);
	Build(aromatic, {6, 6, 6, 6});
	for (long i = 1; i < 4; i++) {
		aromatic.AddBond(0, i);
		aromatic.SetBondOrder(i - 1, BondOrder::kAromaticBond);
	}
	Check(Coordination(aromatic, 0) == 3 && Coordination(aromatic, 1) == 3,
		  "three aromatic bonds count once");
}

static void TestDeleteAtom() {
	for (bool oxygenFirst : {false, true}) {
		Frame frame(nullptr);
		//A carbon, its O and an unrelated C#C, so that indices shift
		Build(frame, oxygenFirst ? std::vector<int>{8, 6, 6, 6} : std::vector<int>{6, 8, 6, 6});
		const long o = oxygenFirst ? 0 : 1, c = 1 - o;
		frame.AddBond(c, o);
		frame.SetBondOrder(0, BondOrder::kDoubleBond);
		frame.AddBond(2, 3);
		frame.SetBondOrder(1, BondOrder::kTripleBond);
		const bool before = Coordination(frame, c) == 3;
		frame.DeleteAtom(o);
		Check(before && Coordination(frame, 0) == 4 && Coordination(frame, 1) == 2 &&
				  Coordination(frame, 2) == 2,
			  std::string("deleting the O of C=O, numbered ") + (oxygenFirst ? "before" : "after") +
				  " the C");
	}
}

static void TestOtherElements() {
	Frame frame(nullptr);
	Build(frame, {6, 8, 6, 7, 1, 26, 26});
	frame.AddBond(0, 1);
	frame.SetBondOrder(0, BondOrder::kDoubleBond);
	frame.AddBond(2, 3);
	frame.SetBondOrder(1, BondOrder::kTripleBond);
	Check(Coordination(frame, 1) == 1 &&
			  SceneBuilderTestAccess::Atom(frame, 1).GetLonePairCount() == 2,
		  "O in C=O is one-coordinate with two lone pairs");
	Check(Coordination(frame, 3) == 1 &&
			  SceneBuilderTestAccess::Atom(frame, 3).GetLonePairCount() == 1,
		  "N in C#N is one-coordinate with one lone pair");
	const short hydrogen = Coordination(frame, 4), iron = Coordination(frame, 5);
	frame.AddBond(4, 0);
	frame.SetBondOrder(2, BondOrder::kDoubleBond);
	frame.AddBond(5, 6);
	frame.SetBondOrder(3, BondOrder::kDoubleBond);
	Check(Coordination(frame, 4) == hydrogen, "hydrogen never changes");
	Check(Coordination(frame, 5) == iron && Coordination(frame, 6) == iron,
		  "a metal is left alone");
}

static void TestChosenCoordination() {
	Frame frame(nullptr);
	Build(frame, {6, 1});
	SceneBuilderTestAccess::Atom(frame, 0).SetCoordinationNumber(3);
	frame.AddBond(0, 1);
	frame.SetBondOrder(0, BondOrder::kHydrogenBond);
	frame.SetBondOrder(0, BondOrder::kSingleBond);
	Drag(frame, 1.09f);
	frame.DeleteBond(0);
	Check(Coordination(frame, 0) == 3, "a chosen coordination survives changes of single bonds");

	Frame raised(nullptr);
	Build(raised, {7, 8});
	Check(SceneBuilderTestAccess::Atom(raised, 0).DefaultCoordinationNumber() == 3,
		  "nitrogen defaults to three, so five is raised");
	SceneBuilderTestAccess::Atom(raised, 0).SetCoordinationNumber(5);
	raised.AddBond(0, 1);
	raised.SetBondOrder(0, BondOrder::kDoubleBond);
	Check(Coordination(raised, 0) == 4, "a raised coordination goes down by the difference");
	raised.SetBondOrder(0, BondOrder::kSingleBond);
	Check(Coordination(raised, 0) == 5, "and up again");
}

int main(int argc, char ** argv) {
	if (argc != 2) {
		std::fprintf(stderr, "usage: %s <preferences>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) return 2;

	MoleculeData data(NULL);
	data.NewAtom(6, CPoint3D(0.0f, 0.0f, 0.0f));
	Frame * frame = data.GetCurrentFramePtr();
	if (!frame || frame->GetNumAtoms() != 1) return 3;
	const short coordination = SceneBuilderTestAccess::Atom(*frame, 0).GetCoordinationNumber();
	Check(coordination == 4 && SceneBuilderTestAccess::Atom(*frame, 0).GetLonePairCount() == 0,
		  "a carbon is four-coordinate without lone pairs");

	// Off by default: the same scene as before bond sites existed.
	Scene off = SceneBuilder::BuildMolecularGeometry(data, *gPreferences);
	Check(off.bondSites.empty() && !off.showBondSites && off.Dump().find("bond_site") == std::string::npos,
		  "no sites and no dump lines unless asked for");

	SceneDisplayState editing;
	editing.showBondSites = true;
	Scene lone = SceneBuilder::BuildMolecularGeometry(data, *gPreferences, editing);
	Check(lone.showBondSites && lone.bondSites.size() == 4, "a bare carbon has four sites");
	bool numbered = true;
	bool unit = true;
	bool drawn = true;
	for (size_t i = 0; i < lone.bondSites.size(); i++) {
		const SceneBondSite & site = lone.bondSites[i];
		numbered = numbered && site.atomIndex == 0 && site.site == static_cast<int>(i) &&
			site.PickId() == ScenePickId::BondSite(0, static_cast<uint32_t>(i));
		unit = unit && Near(Dot(site.direction, site.direction), 1.0f);
		drawn = drawn && Near(site.length, 2.0f * lone.atoms[0].drawnRadius) &&
			Near(site.radius, 0.05f) && Near(site.color.r, 0.9f) && Near(site.color.g, 0.1f) &&
			Near(site.color.b, 0.1f) && Near(site.color.a, 1.0f) &&
			Near(site.position.x, 0.0f) && Near(site.position.y, 0.0f);
	}
	Check(numbered, "sites are numbered 0 to 3 and name their atom in the pick id");
	Check(unit, "directions are unit vectors");
	Check(drawn, "rods start at the atom, a diameter long, red, 0.05 wide");
	bool tetrahedral = lone.bondSites.size() == 4 && Near(lone.bondSites[0].direction.y, 1.0f);
	for (size_t i = 0; tetrahedral && i < 4; i++) {
		for (size_t j = i + 1; j < 4; j++) {
			tetrahedral = tetrahedral &&
				Near(Dot(lone.bondSites[i].direction, lone.bondSites[j].direction), -1.0f / 3.0f);
		}
	}
	Check(tetrahedral, "the four sites are tetrahedral, the first along +y");

	// A hydrogen bonded along +x takes one site; the rest are tetrahedral to it.
	data.NewAtom(1, CPoint3D(1.0f, 0.0f, 0.0f));
	frame = data.GetCurrentFramePtr();
	frame->AddBond(0, 1, BondOrder::kSingleBond);
	Scene bonded = SceneBuilder::BuildMolecularGeometry(data, *gPreferences, editing);
	std::vector<const SceneBondSite *> carbon = SitesOf(bonded, 0);
	Check(carbon.size() == 3, "bonding one atom leaves three sites on the carbon");
	bool away = true;
	for (const SceneBondSite * site : carbon) away = away && Near(Dot(site->direction, CPoint3D(1.0f, 0.0f, 0.0f)), -1.0f / 3.0f);
	Check(away, "each remaining site is a tetrahedral angle from the bond");
	Check(SitesOf(bonded, 1).empty(), "the hydrogen, with its one bond made, has none");
	bool ascending = true;
	for (size_t i = 1; i < bonded.bondSites.size(); i++) {
		ascending = ascending && bonded.bondSites[i - 1].atomIndex <= bonded.bondSites[i].atomIndex;
	}
	Check(ascending, "sites are grouped by atom, ascending");
	const std::vector<BondSite> direct = SceneBuilder::BondSiteDirections(*frame, 0);
	bool agree = direct.size() == carbon.size();
	for (size_t i = 0; agree && i < direct.size(); i++) {
		agree = direct[i].site == carbon[i]->site && Near(direct[i].direction.x, carbon[i]->direction.x) &&
			Near(direct[i].direction.y, carbon[i]->direction.y) && Near(direct[i].direction.z, carbon[i]->direction.z);
	}
	Check(agree, "the scene records are what SceneBuilder::BondSiteDirections returns");

	// An atom that is not drawn as a sphere has no sites to pick.
	SceneBuilderTestAccess::Atom(*frame, 0).SetInvisibility(true);
	Scene hidden = SceneBuilder::BuildMolecularGeometry(data, *gPreferences, editing);
	Check(SitesOf(hidden, 0).empty(), "an invisible atom has no sites");
	SceneBuilderTestAccess::Atom(*frame, 0).SetInvisibility(false);

	SceneBuilderTestAccess::Atom(*frame, 0).IsSymmetryUnique(false);
	SceneDisplayState ghosting = editing;
	ghosting.symmetryEdit = true;
	Scene ghost = SceneBuilder::BuildMolecularGeometry(data, *gPreferences, ghosting);
	Check(SitesOf(ghost, 0).empty(), "a symmetry ghost has no sites");
	SceneBuilderTestAccess::Atom(*frame, 0).IsSymmetryUnique(true);

	// The dump lists the sites, and only when they are shown.
	const std::string dump = bonded.Dump();
	Check(dump.find("bond_sites: 3\n") != std::string::npos && dump.find("bond_site 0 ") != std::string::npos,
		  "the dump lists the sites when shown");

	TestBondLength();
	TestBondEdits();
	TestDeleteAtom();
	TestOtherElements();
	TestChosenCoordination();

	std::printf("%s\n", gFailures == 0 ? "PASS" : "FAILED");
	return gFailures == 0 ? 0 : 1;
}
