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

