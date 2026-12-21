// Links the translation units that include one header each, first, to prove
// the header does not depend on what the includer happened to include before.
int HeaderFirst_XML(void);
int HeaderFirst_Gradient(void);
int HeaderFirst_Internals(void);

int main() {
	return HeaderFirst_XML() + HeaderFirst_Gradient() + HeaderFirst_Internals();
}
