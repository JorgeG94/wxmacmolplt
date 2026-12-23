/*
 * Checks the text a surface produces: its default and custom labels, the label
 * element of its CML, and the text export of 1D, 2D and 3D grids. These are
 * compared with literal text, so changing how the strings are built cannot
 * change a byte unnoticed.
 *
 * Usage: core_surface_text_test <MacMolPlt.Prefs.xml>
 */

#include "Globals.h"
#include "BFiles.h"
#include "Prefs.h"
#include "SurfaceTypes.h"
#include "CML.h"
#include "XML.hpp"
#include "TestPrefs.h"

#include <cstdio>
#include <functional>
#include <memory>
#include <sstream>
#include <string>

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	if (!ok) gFailures++;
}

static void CheckText(const std::string & got, const std::string & expected, const std::string & what) {
	Check(got == expected, what);
	if (got != expected)
		std::printf("--- expected\n%s\n--- got\n%s\n---\n", expected.c_str(), got.c_str());
}

/// Reaches the grids, which the surface classes keep protected.
class SceneBuilderTestAccess {
public:
	static void Fill(Surf1DBase & s, const std::vector<float> & values) {
		s.NumGridPoints = (long) values.size();
		s.AllocateGrid((long) values.size());
		s.Grid = values;
	}
	static void Fill(Surf2DBase & s, long points, const std::vector<float> & values) {
		s.NumGridPoints = points;
		s.AllocateGrid(points * points);
		s.Grid = values;
		CPoint3D origin(-1.0f, 0.5f, 0.0f), xInc(0.25f, 0.0f, 0.0f), yInc(0.0f, 0.125f, 0.0f);
		s.SetOrigin(&origin);
		s.SetXIncrement(&xInc);
		s.SetYIncrement(&yInc);
	}
	static void Fill(Surf3DBase & s, long points, const std::vector<float> & values) {
		s.SetNumXGridPoints(points);
		s.SetNumYGridPoints(points);
		s.SetNumZGridPoints(points);
		s.NumGridPoints = points;
		s.AllocateGrid(points * points * points);
		s.Grid = values;
		CPoint3D origin(-0.5f, 0.0f, 1.5f);
		s.SetOrigin(&origin);
		s.SetXGridInc(0.5f);
		s.SetYGridInc(0.25f);
		s.SetZGridInc(1e-5f);
	}
};
typedef SceneBuilderTestAccess Access;

/// What a surface writes through a BufferFile, as text.
static std::string Written(const std::function<void(BufferFile *)> & write) {
	std::unique_ptr<FILE, int (*)(FILE *)> file(tmpfile(), fclose);
	if (!file) return "(no temporary file)";
	{
		BufferFile buffer(file.get(), true);
		write(&buffer);
	}
	fflush(file.get());
	const long size = ftell(file.get());
	rewind(file.get());
	std::string text((size_t) (size > 0 ? size : 0), '\0');
	if (size > 0 && fread(&text[0], 1, text.size(), file.get()) != text.size()) return "(short read)";
	return text;
}

static std::string Cml(const Surface & surface) {
	XMLDocument document("root", true);
	surface.WriteXML(document.getDocumentRoot());
	std::ostringstream out;
	out << document;
	return out.str();
}

static std::string LabelOf(Surface & surface, bool visible) {
	surface.SetVisibility(visible);
	const char * label = surface.GetLabel();
	return label ? label : "(null)";
}

static void TestDefaultLabels() {
	{ General2DSurface s(gPreferences);
	  CheckText(LabelOf(s, false), "General 2D surface", "general 2D label");
	  CheckText(LabelOf(s, true), "General 2D surface Visible", "general 2D label, visible"); }
	{ General3DSurface s(gPreferences);
	  CheckText(LabelOf(s, false), "General 3D surface", "general 3D label");
	  CheckText(LabelOf(s, true), "General 3D surface Visible", "general 3D label, visible"); }
	{ MEP2DSurface s(gPreferences);
	  CheckText(LabelOf(s, false), "2D Molecular Electrostatic Potential", "2D MEP label");
	  CheckText(LabelOf(s, true), "2D Molecular Electrostatic Potential Visible", "2D MEP label, visible"); }
	{ MEP3DSurface s(gPreferences);
	  CheckText(LabelOf(s, false), "3D Molecular Electrostatic Potential", "3D MEP label");
	  CheckText(LabelOf(s, true), "3D Molecular Electrostatic Potential Visible", "3D MEP label, visible"); }
	{ TEDensity1DSurface s(gPreferences);
	  CheckText(LabelOf(s, false), "1D Total Electron Density", "1D density label");
	  CheckText(LabelOf(s, true), "1D Total Electron Density Visible", "1D density label, visible"); }
	{ TEDensity2DSurface s(gPreferences);
	  CheckText(LabelOf(s, false), "2D Total Electron Density", "2D density label");
	  CheckText(LabelOf(s, true), "2D Total Electron Density Visible", "2D density label, visible"); }
	{ TEDensity3DSurface s(gPreferences);
	  CheckText(LabelOf(s, false), "3D Total Electron Density", "3D density label");
	  CheckText(LabelOf(s, true), "3D Total Electron Density Visible", "3D density label, visible"); }
}

static void TestOrbitalLabels() {
	struct Case {long options; long orbital; const char * text;};
	const Case cases[] = {
		{0, -1, "Orbital"},
		{0, 0, "Orbital 1"},
		{1, -1, "Orbital AO #"},
		{1, 11, "Orbital AO # 12"},
		{2, 4, "Orbital MO # 5"},
		{4, 4, "Orbital LMO # 5"},
		{1 | 2, 0, "Orbital AO # 1"},			// AO wins over MO
		{2 | 4, 0, "Orbital MO # 1"},
		{8, 2, "Orbital 3"},					// bits that do not name a type add nothing
		{16 | 2, 99999, "Orbital MO # 100000"},
	};
	for (const Case & c : cases) {
		const std::string what = std::string(c.text) + " (options " + std::to_string(c.options) + ")";
		Orb2DSurface plane(gPreferences);
		plane.SetOptions(c.options);
		plane.SetTargetOrb(c.orbital);
		CheckText(LabelOf(plane, false), std::string("2D ") + c.text, "2D " + what);
		CheckText(LabelOf(plane, true), std::string("2D ") + c.text + " Visible", "2D " + what + ", visible");
		Orb3DSurface solid(gPreferences);
		solid.SetOptions(c.options);
		solid.SetTargetOrb(c.orbital);
		CheckText(LabelOf(solid, false), std::string("3D ") + c.text, "3D " + what);
		CheckText(LabelOf(solid, true), std::string("3D ") + c.text + " Visible", "3D " + what + ", visible");
	}
	// The label follows the settings until the user names the surface.
	Orb3DSurface surface(gPreferences);
	surface.SetTargetOrb(1);
	CheckText(LabelOf(surface, false), "3D Orbital 2", "label before the orbital changes");
	surface.SetTargetOrb(2);
	CheckText(LabelOf(surface, false), "3D Orbital 3", "default label follows the orbital");
}

static void TestCustomLabels() {
	General3DSurface surface(gPreferences);
	Check(surface.DefaultLabel(), "a new surface has the default label");
	surface.SetLabel("HOMO, isovalue 0.05");
	Check(!surface.DefaultLabel(), "SetLabel makes the label the user's");
	CheckText(LabelOf(surface, true), "HOMO, isovalue 0.05", "a custom label is not changed by visibility");
	std::string longLabel(300, 'x');
	surface.SetLabel(longLabel.c_str());
	CheckText(LabelOf(surface, true), longLabel, "a long custom label is kept whole");
	surface.SetLabel(NULL);
	Check(surface.DefaultLabel(), "SetLabel(NULL) restores the default label");
	CheckText(LabelOf(surface, true), "General 3D surface Visible", "default label after SetLabel(NULL)");
}

/// The settings dialogs edit a copy made from a pointer and then copy it back.
template <class Surface3>
static void CheckLabelCopies(const char * name) {
	Surface3 original(gPreferences);
	original.SetLabel("kept label");
	std::unique_ptr<Surface3> copy(new Surface3(&original));
	CheckText(LabelOf(*copy, false), "kept label", std::string(name) + ": the copy has the custom label");
	Check(!copy->DefaultLabel(), std::string(name) + ": the copy's label is custom too");
	copy->SetLabel("edited label");
	CheckText(LabelOf(original, false), "kept label", std::string(name) + ": editing the copy leaves the original alone");
	original.UpdateData(copy.get());
	CheckText(LabelOf(original, false), "edited label", std::string(name) + ": UpdateData takes the custom label");
	Check(!original.DefaultLabel(), std::string(name) + ": UpdateData keeps the label custom");
	copy->SetLabel(NULL);
	original.UpdateData(copy.get());
	Check(original.DefaultLabel(), std::string(name) + ": UpdateData takes the default label back");
	Check(LabelOf(original, false) != "edited label" && LabelOf(original, false) != "(null)" && !LabelOf(original, false).empty(),
		  std::string(name) + ": the default label is made again");
	std::unique_ptr<Surface3> plain(new Surface3(&original));
	Check(plain->DefaultLabel() && LabelOf(*plain, false) == LabelOf(original, false),
		  std::string(name) + ": a copy of a default label is default");
}

static void TestLabelCopies() {
	CheckLabelCopies<Orb2DSurface>("Orb2D");
	CheckLabelCopies<Orb3DSurface>("Orb3D");
	CheckLabelCopies<MEP2DSurface>("MEP2D");
	CheckLabelCopies<TEDensity2DSurface>("TED2D");
}

static void TestLabelInCML() {
	General2DSurface surface(gPreferences);
	const std::string fresh = Cml(surface);
	Check(fresh.find("<Label>") == std::string::npos, "no label element before the label is asked for");
	surface.SetVisibility(true);
	surface.GetLabel();
	Check(Cml(surface).find("<SurfaceId>0</SurfaceId>\n<Label>General 2D surface Visible</Label>\n") != std::string::npos,
		  "the default label is written after the id");
	surface.SetLabel("a <b> & c");
	Check(Cml(surface).find("<Label>a &lt;b&gt; &amp; c</Label>") != std::string::npos,
		  "a custom label is written escaped");
}

/// Reading the maximum MEP value of a 3D density must not touch the target orbital
/// set: the reader used to fall through from one element to the other, so an integer
/// value became the target set.
static void TestDensity3DReadKeepsOrbitalSet() {
	TEDensity3DSurface written(gPreferences);
	written.SetMaxSurfaceValue(2.0f);
	written.setTargetOrbSet(-1);
	XMLDocument document("root", true);
	written.WriteXML(document.getDocumentRoot());
	XMLElement * description = document.getDocumentRoot()->getFirstChild();
	Check(description != NULL, "3D density writes a surface description");
	if (!description) return;
	TEDensity3DSurface read(description);
	Check(read.GetMaxSurfaceValue() == 2.0f, "3D density max value survives CML");
	Check(read.getTargetOrbSet() == -1, "3D density max value does not become the target orbital set");
}

/// An endpoint element sets only its own endpoint and never reads the grid: the 1D
/// reader used to fall through from the first endpoint to the second and from the
/// second to the grid, which freed a grid that came before the second endpoint.
static void TestSurface1DReadEndpoints() {
	{
		TEDensity1DSurface s(gPreferences);
		const CPoint3D end0 = s.End;
		XMLDocument document("root", true);
		XMLElement * element = document.getDocumentRoot()->addChildElement(CML_convert(MMP_1DSurface));
		XMLElement * start = element->addChildElement(CML_convert(MMP_SurfEndpoint1));
		start->addAttribute(CML_convert(X3Attr), "1.5");
		start->addAttribute(CML_convert(Y3Attr), "2.5");
		start->addAttribute(CML_convert(Z3Attr), "3.5");
		s.Read1DXML(element);
		Check(s.Start.x == 1.5f && s.Start.y == 2.5f && s.Start.z == 3.5f, "1D first endpoint sets the start");
		Check(s.End.x == end0.x && s.End.y == end0.y && s.End.z == end0.z, "1D first endpoint leaves the end alone");
	}
	{
		TEDensity1DSurface s(gPreferences);
		XMLDocument document("root", true);
		XMLElement * element = document.getDocumentRoot()->addChildElement(CML_convert(MMP_1DSurface));
		element->addChildElement(CML_convert(MMP_SurfNumGridPoints), "2");
		element->addChildElement(CML_convert(MMP_SurfGrid), "1 2 3 4");
		XMLElement * end = element->addChildElement(CML_convert(MMP_SurfEndpoint2));
		end->addAttribute(CML_convert(X3Attr), "4.5");
		s.Read1DXML(element);
		Check(s.End.x == 4.5f, "1D second endpoint sets the end");
		Check(s.HasGrid(), "1D second endpoint keeps the grid read before it");
	}
}

static void TestTextExport() {
	{
		TEDensity1DSurface line(gPreferences);
		Access::Fill(line, {0.5f, -1.25f, 2.0f, 0.0f, 1e-5f, 123456789.0f, -0.0f});
		line.SetVisibility(true);
		CheckText(Written([&](BufferFile * b) {line.Export(b, Surface::TXTFILE);}),
			"1D Total Electron Density Visible\n"
			"7   //# points\n"
			"0 0 0   //Origin of the Line\n"
			"1 0 0   //End of the Line\n"
			"0.5 -1.25 2 0 1e-05 \n"
			"1.23457e+08 -0 \n",
			"1D text export");
	}
	{
		Orb2DSurface plane(gPreferences);
		plane.SetTargetOrb(1);
		Access::Fill(plane, 3, {1, 2, 3, 4, 5, 6, 7, 8, 0.1f});
		CheckText(Written([&](BufferFile * b) {plane.Export(b, Surface::TXTFILE);}),
			"2D Orbital 2\n"
			"3    //# grid points\n"
			"-1 0.5 0   //Origin of the 2D grid\n"
			"0.25 0 0   //X inc vector\n"
			"0 0.125 0   //Y inc vector\n"
			"1 2 3 4 5 \n"
			"6 7 8 0.1 \n",
			"2D text export");
	}
	{
		Orb3DSurface solid(gPreferences);
		solid.SetOptions(2);
		solid.SetTargetOrb(0);
		solid.SetLabel("a custom label");
		Access::Fill(solid, 2, {0.5f, -1.25f, 2.0f, 0.0f, 1e-5f, 123456789.0f, -0.0f, 1.0f / 3.0f});
		CheckText(Written([&](BufferFile * b) {solid.Export(b, Surface::TXTFILE);}),
			"a custom label\n"
			"2 2 2   //nx ny nz\n"
			"-0.5 0 1.5   //Origin of the 3D grid\n"
			"0.5 0.25 1e-05   //x increment, y inc, z inc/ grid(x(y(z)))\n"
			"0.5 -1.25 2 0 1e-05 \n"
			"1.23457e+08 -0 0.333333 \n",
			"3D text export");
		CheckText(Written([&](BufferFile * b) {solid.Export(b, Surface::CCP4FILE);}), "", "3D CCP4 export writes nothing yet");
	}
	{
		General3DSurface empty(gPreferences);
		CheckText(Written([&](BufferFile * b) {empty.Export(b, Surface::TXTFILE);}), "", "a surface without a grid exports nothing");
	}
}

int main(int argc, char ** argv) {
	if (argc != 2) {
		std::fprintf(stderr, "usage: %s <preferences>\n", argv[0]);
		return 2;
	}
	if (!LoadTestPreferences(argv[1])) return 2;
	TestDefaultLabels();
	TestOrbitalLabels();
	TestCustomLabels();
	TestLabelCopies();
	TestLabelInCML();
	TestTextExport();
	TestSurface1DReadEndpoints();
	TestDensity3DReadKeepsOrbitalSet();
	if (gFailures) std::printf("%d check(s) failed\n", gFailures);
	return gFailures ? 1 : 0;
}
