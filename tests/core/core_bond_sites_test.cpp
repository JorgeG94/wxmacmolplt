/*
 * Checks the bonding sites the scene builder resolves for the builder's edit
 * mode: which sites an atom has, where they point, how they are drawn and the
 * pick ids they carry. Builds a methane-like carbon by hand.
 *
 * Usage: core_bond_sites_test <MacMolPlt.Prefs.xml>
 */

#include "BondSites.h"
#include "Globals.h"
#include "Frame.h"
#include "MoleculeData.h"
#include "Prefs.h"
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

	std::printf("%s\n", gFailures == 0 ? "PASS" : "FAILED");
	return gFailures == 0 ? 0 : 1;
}
