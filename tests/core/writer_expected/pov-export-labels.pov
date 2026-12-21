#include "transforms.inc"

camera {
	location <0, 0, 0>
	sky <0, 1, 0>
	look_at <0, 0, -1>
}

light_source {
	<6, 6, 12>, rgb <1, 1, 1>
}

light_source {
	<-6, 6, 12>, rgb <1, 1, 1>
}

background {
	rgb <1, 1, 1>
}

#declare AtomBondFinish = finish {specular 0.95 roughness 0.005}
#declare SurfaceFinish = finish {specular 0.95 roughness 0.001}

union {
sphere {
	<1.187900, -0.382900, 0.000000>, 0.385000
	texture {
		pigment {color rgb <0.269714, 0.269714, 0.269714>}
		finish {AtomBondFinish}
	}
}

sphere {
	<0.000000, 0.552600, 0.000000>, 0.385000
	texture {
		pigment {color rgb <0.269714, 0.269714, 0.269714>}
		finish {AtomBondFinish}
	}
}

sphere {
	<-1.186700, -0.247200, 0.000000>, 0.365000
	texture {
		pigment {color rgb <0.999985, 0.000000, 0.000000>}
		finish {AtomBondFinish}
	}
}

sphere {
	<2.098000, 0.206900, 0.000000>, 0.185000
	texture {
		pigment {color rgb <0.999985, 0.999985, 0.999985>}
		finish {AtomBondFinish}
	}
}

sphere {
	<1.180200, -1.009000, 0.882600>, 0.185000
	texture {
		pigment {color rgb <0.999985, 0.999985, 0.999985>}
		finish {AtomBondFinish}
	}
}

sphere {
	<1.180200, -1.009000, -0.882600>, 0.185000
	texture {
		pigment {color rgb <0.999985, 0.999985, 0.999985>}
		finish {AtomBondFinish}
	}
}

sphere {
	<0.000000, 1.196000, 0.880000>, 0.185000
	texture {
		pigment {color rgb <0.999985, 0.999985, 0.999985>}
		finish {AtomBondFinish}
	}
}

sphere {
	<0.000000, 1.196000, -0.880000>, 0.185000
	texture {
		pigment {color rgb <0.999985, 0.999985, 0.999985>}
		finish {AtomBondFinish}
	}
}

sphere {
	<-1.945900, 0.323300, 0.000000>, 0.185000
	texture {
		pigment {color rgb <0.999985, 0.999985, 0.999985>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<0.000000, 0.552600, 0.000000>, <0.593950, 0.084850, 0.000000>, 0.068000
	texture {
		pigment {color rgb <0.269714, 0.269714, 0.269714>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<1.187900, -0.382900, 0.000000>, <0.593950, 0.084850, 0.000000> 0.068000
	texture {
		pigment {color rgb <0.269714, 0.269714, 0.269714>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<-1.186700, -0.247200, 0.000000>, <-0.601642, 0.147111, 0.000000>, 0.068000
	texture {
		pigment {color rgb <0.999985, 0.000000, 0.000000>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<0.000000, 0.552600, 0.000000>, <-0.601642, 0.147111, 0.000000> 0.068000
	texture {
		pigment {color rgb <0.269714, 0.269714, 0.269714>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<2.098000, 0.206900, 0.000000>, <1.726869, -0.033616, 0.000000>, 0.068000
	texture {
		pigment {color rgb <0.999985, 0.999985, 0.999985>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<1.187900, -0.382900, 0.000000>, <1.726869, -0.033616, 0.000000> 0.068000
	texture {
		pigment {color rgb <0.269714, 0.269714, 0.269714>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<1.180200, -1.009000, 0.882600>, <1.183338, -0.753807, 0.522860>, 0.068000
	texture {
		pigment {color rgb <0.999985, 0.999985, 0.999985>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<1.187900, -0.382900, 0.000000>, <1.183338, -0.753807, 0.522860> 0.068000
	texture {
		pigment {color rgb <0.269714, 0.269714, 0.269714>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<1.180200, -1.009000, -0.882600>, <1.183338, -0.753807, -0.522860>, 0.068000
	texture {
		pigment {color rgb <0.999985, 0.999985, 0.999985>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<1.187900, -0.382900, 0.000000>, <1.183338, -0.753807, -0.522860> 0.068000
	texture {
		pigment {color rgb <0.269714, 0.269714, 0.269714>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<0.000000, 1.196000, 0.880000>, <0.000000, 0.933321, 0.520725>, 0.068000
	texture {
		pigment {color rgb <0.999985, 0.999985, 0.999985>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<0.000000, 0.552600, 0.000000>, <0.000000, 0.933321, 0.520725> 0.068000
	texture {
		pigment {color rgb <0.269714, 0.269714, 0.269714>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<0.000000, 1.196000, -0.880000>, <0.000000, 0.933321, -0.520725>, 0.068000
	texture {
		pigment {color rgb <0.999985, 0.999985, 0.999985>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<0.000000, 0.552600, 0.000000>, <0.000000, 0.933321, -0.520725> 0.068000
	texture {
		pigment {color rgb <0.269714, 0.269714, 0.269714>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<-1.945900, 0.323300, 0.000000>, <-1.638250, 0.092117, 0.000000>, 0.068000
	texture {
		pigment {color rgb <0.999985, 0.999985, 0.999985>}
		finish {AtomBondFinish}
	}
}

cylinder {
	<-1.186700, -0.247200, 0.000000>, <-1.638250, 0.092117, 0.000000> 0.068000
	texture {
		pigment {color rgb <0.999985, 0.000000, 0.000000>}
		finish {AtomBondFinish}
	}
}


	matrix <1.000000, 0.000000, 0.000000,
	        0.000000, 1.000000, 0.000000,
	        0.000000, 0.000000, 1.000000,
	        0.000000, 0.000000, 0.000000>

	scale <-1, 1, 1>

	translate <0, 0, -3.000000>
}

#declare Atom_000 =    text {      ttf "timrom.ttf", "H", 0.01, 0   }

#declare Atom_001 =    text {      ttf "timrom.ttf", "He", 0.01, 0   }

#declare Atom_002 =    text {      ttf "timrom.ttf", "Li", 0.01, 0   }

#declare Atom_003 =    text {      ttf "timrom.ttf", "Be", 0.01, 0   }

#declare Atom_004 =    text {      ttf "timrom.ttf", "B", 0.01, 0   }

#declare Atom_005 =    text {      ttf "timrom.ttf", "C", 0.01, 0   }

#declare Atom_006 =    text {      ttf "timrom.ttf", "N", 0.01, 0   }

#declare Atom_007 =    text {      ttf "timrom.ttf", "O", 0.01, 0   }

#declare Atom_008 =    text {      ttf "timrom.ttf", "F", 0.01, 0   }

#declare Atom_009 =    text {      ttf "timrom.ttf", "Ne", 0.01, 0   }

#declare Atom_010 =    text {      ttf "timrom.ttf", "Na", 0.01, 0   }

#declare Atom_011 =    text {      ttf "timrom.ttf", "Mg", 0.01, 0   }

#declare Atom_012 =    text {      ttf "timrom.ttf", "Al", 0.01, 0   }

#declare Atom_013 =    text {      ttf "timrom.ttf", "Si", 0.01, 0   }

#declare Atom_014 =    text {      ttf "timrom.ttf", "P", 0.01, 0   }

#declare Atom_015 =    text {      ttf "timrom.ttf", "S", 0.01, 0   }

#declare Atom_016 =    text {      ttf "timrom.ttf", "Cl", 0.01, 0   }

#declare Atom_017 =    text {      ttf "timrom.ttf", "Ar", 0.01, 0   }

#declare Atom_018 =    text {      ttf "timrom.ttf", "K", 0.01, 0   }

#declare Atom_019 =    text {      ttf "timrom.ttf", "Ca", 0.01, 0   }

#declare Atom_020 =    text {      ttf "timrom.ttf", "Sc", 0.01, 0   }

#declare Atom_021 =    text {      ttf "timrom.ttf", "Ti", 0.01, 0   }

#declare Atom_022 =    text {      ttf "timrom.ttf", "V", 0.01, 0   }

#declare Atom_023 =    text {      ttf "timrom.ttf", "Cr", 0.01, 0   }

#declare Atom_024 =    text {      ttf "timrom.ttf", "Mn", 0.01, 0   }

#declare Atom_025 =    text {      ttf "timrom.ttf", "Fe", 0.01, 0   }

#declare Atom_026 =    text {      ttf "timrom.ttf", "Co", 0.01, 0   }

#declare Atom_027 =    text {      ttf "timrom.ttf", "Ni", 0.01, 0   }

#declare Atom_028 =    text {      ttf "timrom.ttf", "Cu", 0.01, 0   }

#declare Atom_029 =    text {      ttf "timrom.ttf", "Zn", 0.01, 0   }

#declare Atom_030 =    text {      ttf "timrom.ttf", "Ga", 0.01, 0   }

#declare Atom_031 =    text {      ttf "timrom.ttf", "Ge", 0.01, 0   }

#declare Atom_032 =    text {      ttf "timrom.ttf", "As", 0.01, 0   }

#declare Atom_033 =    text {      ttf "timrom.ttf", "Se", 0.01, 0   }

#declare Atom_034 =    text {      ttf "timrom.ttf", "Br", 0.01, 0   }

#declare Atom_035 =    text {      ttf "timrom.ttf", "Kr", 0.01, 0   }

#declare Atom_036 =    text {      ttf "timrom.ttf", "Rb", 0.01, 0   }

#declare Atom_037 =    text {      ttf "timrom.ttf", "Sr", 0.01, 0   }

#declare Atom_038 =    text {      ttf "timrom.ttf", "Y", 0.01, 0   }

#declare Atom_039 =    text {      ttf "timrom.ttf", "Zr", 0.01, 0   }

#declare Atom_040 =    text {      ttf "timrom.ttf", "Nb", 0.01, 0   }

#declare Atom_041 =    text {      ttf "timrom.ttf", "Mo", 0.01, 0   }

#declare Atom_042 =    text {      ttf "timrom.ttf", "Tc", 0.01, 0   }

#declare Atom_043 =    text {      ttf "timrom.ttf", "Ru", 0.01, 0   }

#declare Atom_044 =    text {      ttf "timrom.ttf", "Rh", 0.01, 0   }

#declare Atom_045 =    text {      ttf "timrom.ttf", "Pd", 0.01, 0   }

#declare Atom_046 =    text {      ttf "timrom.ttf", "Ag", 0.01, 0   }

#declare Atom_047 =    text {      ttf "timrom.ttf", "Cd", 0.01, 0   }

#declare Atom_048 =    text {      ttf "timrom.ttf", "In", 0.01, 0   }

#declare Atom_049 =    text {      ttf "timrom.ttf", "Sn", 0.01, 0   }

#declare Atom_050 =    text {      ttf "timrom.ttf", "Sb", 0.01, 0   }

#declare Atom_051 =    text {      ttf "timrom.ttf", "Te", 0.01, 0   }

#declare Atom_052 =    text {      ttf "timrom.ttf", "I", 0.01, 0   }

#declare Atom_053 =    text {      ttf "timrom.ttf", "Xe", 0.01, 0   }

#declare Atom_054 =    text {      ttf "timrom.ttf", "Cs", 0.01, 0   }

#declare Atom_055 =    text {      ttf "timrom.ttf", "Ba", 0.01, 0   }

#declare Atom_056 =    text {      ttf "timrom.ttf", "La", 0.01, 0   }

#declare Atom_057 =    text {      ttf "timrom.ttf", "Ce", 0.01, 0   }

#declare Atom_058 =    text {      ttf "timrom.ttf", "Pr", 0.01, 0   }

#declare Atom_059 =    text {      ttf "timrom.ttf", "Nd", 0.01, 0   }

#declare Atom_060 =    text {      ttf "timrom.ttf", "Pm", 0.01, 0   }

#declare Atom_061 =    text {      ttf "timrom.ttf", "Sm", 0.01, 0   }

#declare Atom_062 =    text {      ttf "timrom.ttf", "Eu", 0.01, 0   }

#declare Atom_063 =    text {      ttf "timrom.ttf", "Gd", 0.01, 0   }

#declare Atom_064 =    text {      ttf "timrom.ttf", "Tb", 0.01, 0   }

#declare Atom_065 =    text {      ttf "timrom.ttf", "Dy", 0.01, 0   }

#declare Atom_066 =    text {      ttf "timrom.ttf", "Ho", 0.01, 0   }

#declare Atom_067 =    text {      ttf "timrom.ttf", "Er", 0.01, 0   }

#declare Atom_068 =    text {      ttf "timrom.ttf", "Tm", 0.01, 0   }

#declare Atom_069 =    text {      ttf "timrom.ttf", "Yb", 0.01, 0   }

#declare Atom_070 =    text {      ttf "timrom.ttf", "Lu", 0.01, 0   }

#declare Atom_071 =    text {      ttf "timrom.ttf", "Hf", 0.01, 0   }

#declare Atom_072 =    text {      ttf "timrom.ttf", "Ta", 0.01, 0   }

#declare Atom_073 =    text {      ttf "timrom.ttf", "W", 0.01, 0   }

#declare Atom_074 =    text {      ttf "timrom.ttf", "Re", 0.01, 0   }

#declare Atom_075 =    text {      ttf "timrom.ttf", "Os", 0.01, 0   }

#declare Atom_076 =    text {      ttf "timrom.ttf", "Ir", 0.01, 0   }

#declare Atom_077 =    text {      ttf "timrom.ttf", "Pt", 0.01, 0   }

#declare Atom_078 =    text {      ttf "timrom.ttf", "Au", 0.01, 0   }

#declare Atom_079 =    text {      ttf "timrom.ttf", "Hg", 0.01, 0   }

#declare Atom_080 =    text {      ttf "timrom.ttf", "Tl", 0.01, 0   }

#declare Atom_081 =    text {      ttf "timrom.ttf", "Pb", 0.01, 0   }

#declare Atom_082 =    text {      ttf "timrom.ttf", "Bi", 0.01, 0   }

#declare Atom_083 =    text {      ttf "timrom.ttf", "Po", 0.01, 0   }

#declare Atom_084 =    text {      ttf "timrom.ttf", "At", 0.01, 0   }

#declare Atom_085 =    text {      ttf "timrom.ttf", "Rn", 0.01, 0   }

#declare Atom_086 =    text {      ttf "timrom.ttf", "Fr", 0.01, 0   }

#declare Atom_087 =    text {      ttf "timrom.ttf", "Ra", 0.01, 0   }

#declare Atom_088 =    text {      ttf "timrom.ttf", "Ac", 0.01, 0   }

#declare Atom_089 =    text {      ttf "timrom.ttf", "Th", 0.01, 0   }

#declare Atom_090 =    text {      ttf "timrom.ttf", "Pa", 0.01, 0   }

#declare Atom_091 =    text {      ttf "timrom.ttf", "U", 0.01, 0   }

#declare Atom_092 =    text {      ttf "timrom.ttf", "Np", 0.01, 0   }

#declare Atom_093 =    text {      ttf "timrom.ttf", "Pu", 0.01, 0   }

#declare Atom_094 =    text {      ttf "timrom.ttf", "Am", 0.01, 0   }

#declare Atom_095 =    text {      ttf "timrom.ttf", "Cm", 0.01, 0   }

#declare Atom_096 =    text {      ttf "timrom.ttf", "Bk", 0.01, 0   }

#declare Atom_097 =    text {      ttf "timrom.ttf", "Cf", 0.01, 0   }

#declare Atom_098 =    text {      ttf "timrom.ttf", "Es", 0.01, 0   }

#declare Atom_099 =    text {      ttf "timrom.ttf", "Fm", 0.01, 0   }

#declare Atom_100 =    text {      ttf "timrom.ttf", "Md", 0.01, 0   }

#declare Atom_101 =    text {      ttf "timrom.ttf", "No", 0.01, 0   }

#declare Atom_102 =    text {      ttf "timrom.ttf", "Lr", 0.01, 0   }

#declare Atom_103 =    text {      ttf "timrom.ttf", "Rf", 0.01, 0   }

#declare Atom_104 =    text {      ttf "timrom.ttf", "Db", 0.01, 0   }

#declare Atom_105 =    text {      ttf "timrom.ttf", "Sg", 0.01, 0   }

#declare Atom_106 =    text {      ttf "timrom.ttf", "Bh", 0.01, 0   }

#declare Atom_107 =    text {      ttf "timrom.ttf", "Hs", 0.01, 0   }

#declare Atom_108 =    text {      ttf "timrom.ttf", "Mt", 0.01, 0   }

#declare Atom_109 =    text {      ttf "timrom.ttf", "Ds", 0.01, 0   }

#declare Atom_110 =    text {      ttf "timrom.ttf", "Rg", 0.01, 0   }

#declare Atom_111 =    text {      ttf "timrom.ttf", "Cn", 0.01, 0   }

#declare Atom_112 =    text {      ttf "timrom.ttf", "Uut", 0.01, 0   }

#declare Atom_113 =    text {      ttf "timrom.ttf", "Fl", 0.01, 0   }

#declare Atom_114 =    text {      ttf "timrom.ttf", "G", 0.01, 0   }

#declare Atom_115 =    text {      ttf "timrom.ttf", "*C", 0.01, 0   }

#declare Atom_116 =    text {      ttf "timrom.ttf", "", 0.01, 0   }

#declare Atom_117 =    text {      ttf "timrom.ttf", "", 0.01, 0   }

#declare Atom_118 =    text {      ttf "timrom.ttf", "", 0.01, 0   }

#declare Atom_119 =    text {      ttf "timrom.ttf", "", 0.01, 0   }

#declare Atom_120 =    text {      ttf "timrom.ttf", "", 0.01, 0   }

#declare Atom_121 =    text {      ttf "timrom.ttf", "", 0.01, 0   }

#declare Atom_122 =    text {      ttf "timrom.ttf", "", 0.01, 0   }

#declare Atom_123 =    text {      ttf "timrom.ttf", "", 0.01, 0   }

#declare Atom_124 =    text {      ttf "timrom.ttf", "", 0.01, 0   }

#declare Atom_125 =    text {      ttf "timrom.ttf", "", 0.01, 0   }

#declare Atom_126 =    text {      ttf "timrom.ttf", "", 0.01, 0   }

#declare Atom_127 =    text {      ttf "timrom.ttf", "", 0.01, 0   }

#declare Atom_128 =    text {      ttf "timrom.ttf", "", 0.01, 0   }

#declare Atom_129 =    text {      ttf "timrom.ttf", "", 0.01, 0   }

union {
object {
   Atom_005
   Center_Trans(Atom_005, x + y)
   scale <0.25, 0.25, 1.0>
   translate <1.187900, -0.382900, 0.385000>
   no_shadow
   pigment { color rgb <0.730286, 0.730286, 0.730286> }
}

object {
   Atom_005
   Center_Trans(Atom_005, x + y)
   scale <0.25, 0.25, 1.0>
   translate <0.000000, 0.552600, 0.385000>
   no_shadow
   pigment { color rgb <0.730286, 0.730286, 0.730286> }
}

object {
   Atom_007
   Center_Trans(Atom_007, x + y)
   scale <0.25, 0.25, 1.0>
   translate <-1.186700, -0.247200, 0.365000>
   no_shadow
   pigment { color rgb <0.000015, 1.000000, 1.000000> }
}

object {
   Atom_000
   Center_Trans(Atom_000, x + y)
   scale <0.25, 0.25, 1.0>
   translate <2.098000, 0.206900, 0.185000>
   no_shadow
   pigment { color rgb <0.000015, 0.000015, 0.000015> }
}

object {
   Atom_000
   Center_Trans(Atom_000, x + y)
   scale <0.25, 0.25, 1.0>
   translate <1.180200, -1.009000, 1.067600>
   no_shadow
   pigment { color rgb <0.000015, 0.000015, 0.000015> }
}

object {
   Atom_000
   Center_Trans(Atom_000, x + y)
   scale <0.25, 0.25, 1.0>
   translate <1.180200, -1.009000, -0.697600>
   no_shadow
   pigment { color rgb <0.000015, 0.000015, 0.000015> }
}

object {
   Atom_000
   Center_Trans(Atom_000, x + y)
   scale <0.25, 0.25, 1.0>
   translate <0.000000, 1.196000, 1.065000>
   no_shadow
   pigment { color rgb <0.000015, 0.000015, 0.000015> }
}

object {
   Atom_000
   Center_Trans(Atom_000, x + y)
   scale <0.25, 0.25, 1.0>
   translate <0.000000, 1.196000, -0.695000>
   no_shadow
   pigment { color rgb <0.000015, 0.000015, 0.000015> }
}

object {
   Atom_000
   Center_Trans(Atom_000, x + y)
   scale <0.25, 0.25, 1.0>
   translate <-1.945900, 0.323300, 0.185000>
   no_shadow
   pigment { color rgb <0.000015, 0.000015, 0.000015> }
}


	scale <-1, 1, 1>

	translate <0, 0, -3.000000>
}
