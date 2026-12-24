#include "BondSites.h"

#include "Frame.h"
#include "Scene.h"
#include "Math3D.h"

#include <algorithm>
#include <cmath>

std::vector<BondSite> SceneBuilder::BondSiteDirections(const Frame & frame, long iatom) {
	const mpAtom *lAtoms = frame.Atoms.data();
	const Bond *lBonds = frame.Bonds.data();
	const long NumBonds = frame.GetNumBonds();

	std::vector<BondSite> sites;
	const short coordination = lAtoms[iatom].GetCoordinationNumber();
	std::vector<const Bond *> bonds;
	long bonded_atoms[6];
	CPoint3D vecs[6];
	size_t i;

	bonds.reserve(6);

	if (coordination == 0) return sites;

	// First we grab all bonds pertaining to the atom.  If the number of bonds
	// exceeds five, then there's no point in showing any bonding sites since
	// the atom is either full or overfull.
	for (long ib = 0; ib < NumBonds; ib++) {
		if (((iatom == lBonds[ib].Atom1) || (iatom == lBonds[ib].Atom2)) &&
			(lBonds[ib].Order > BondOrder::kHydrogenBond)) {
			bonds.push_back(&lBonds[ib]);
		}
	}

	if (bonds.size() >= static_cast<size_t>(coordination)) {
		return sites;
	}

	// We sort the bonds by bond order, and figure out what the atom opposite
	// this one is.  We'll need this info to find the vector between the two
	// atoms.
	std::sort(bonds.begin(), bonds.end(), Bond::RefLessThan);
	for (i = 0; i < bonds.size(); i++) {
		bonded_atoms[i] = (iatom == bonds[i]->Atom1) ?
							bonds[i]->Atom2 : bonds[i]->Atom1;
	}

	// Calculate vectors from central atom to each bonded atom.
	for (i = 0; i < bonds.size(); i++) {
		vecs[i] = lAtoms[bonded_atoms[i]].Position - lAtoms[iatom].Position;
		Normalize3D(&vecs[i]);
	}

	int lpCount = lAtoms[iatom].GetLonePairCount();
	
	float c, s, b;

	Matrix4D rot;
	InitRotationMatrix(rot);
	CPoint3D b1Offset(0.0f, 1.0f, 0.0f);
	if (bonds.size() > 0) {	//orient our frame to the primary bond
		b1Offset = lAtoms[bonded_atoms[0]].Position - lAtoms[iatom].Position;
		Normalize3D(&b1Offset);
		CPoint3D target(0.0f, 1.0f, 0.0f);
		SetRotationMatrix(rot, &target, &b1Offset);
	}

	// Site numbers are counted from 1 in the cases below; BondSite counts from 0.
	auto addSite = [&sites](const CPoint3D & vec, int vecSite) {
		sites.push_back(BondSite{vecSite - 1, vec});
	};

	// If we get here, we know that there are some unbonded sites.
	switch (coordination+lpCount) {

		// Configuration will be linear.
		case 1:
			{
				CPoint3D v(0.0f, 1.0f, 0.0f);
				addSite(v, 1);
			}
			break;

		// Configuration will be linear.
		case 2:
			{
				// If we have no bonds yet of the 2 possible, we draw a site
				// along the y-axis and its inverse.
				if (bonds.size() == 0) {
					CPoint3D v(0.0f, 1.0f, 0.0f);
					addSite(v, 1);
					if (lpCount < 1) {addSite(v * -1.0f, 2);}
				}

				else if (bonds.size() == 1) {
					addSite(vecs[0] * -1.0f, 2);
				}
			}
			break;

		// Configuration will be planar triangular.
		case 3:
			if (bonds.size() == 0) {
				CPoint3D v(0.0f, 1.0f, 0.0f);
				addSite(v, 1);
			}

			if (lpCount < 2) {
				CPoint3D v3;
				if (bonds.size() >= 2) {	//Setup the 3rd vector to have an equal angle to both bonds
					//Just add the two bond vectors and invert
					// CPoint3D offset = lAtoms[secondaryBondedAtm].Position - lAtoms[iatom].Position; 
					// Normalize3D(&offset); 
					// v3 = b1Offset + offset; 
					// Normalize3D(&v3); 
					v3 = (vecs[0] + vecs[1]) * -1.0f;
					Normalize3D(&v3);
				} else { //Draw the 2nd position
					b = sqrt(3.0f / 4.0f);
					CPoint3D v2(-b, -0.5f, 0.0f), temp(b, -0.5f, 0.0f);
					Rotate3DOffset(rot,temp,&v3);
					temp = v2;
					Rotate3DOffset(rot,temp,&v2);
					//When dealing with a single bond check the bonded atom for bonds and align them as
					//appropriate
					if (bonds.size() == 1) {
						bool test = false;
						CPoint3D OtherBondVector;
						for (long ib=0; ib<NumBonds; ib++) {
							if ((bonded_atoms[0] == lBonds[ib].Atom1) &&
								(lBonds[ib].Order > BondOrder::kHydrogenBond) &&
								(lBonds[ib].Atom2 != iatom)) {
								OtherBondVector = lAtoms[lBonds[ib].Atom2].Position - lAtoms[bonded_atoms[0]].Position;
								test = true;
								break;
							} else if ((bonded_atoms[0] == lBonds[ib].Atom2) &&
									   (lBonds[ib].Order > BondOrder::kHydrogenBond) &&
									   (lBonds[ib].Atom1 != iatom)) {
								OtherBondVector = lAtoms[lBonds[ib].Atom1].Position - lAtoms[bonded_atoms[0]].Position;
								test = true;
								break;
							}
						}
						if (test) {
							Normalize3D(&OtherBondVector);
							float dp = DotProduct3D(&OtherBondVector, &b1Offset);
							if (fabs(dp) < 0.99) {
								CPoint3D cross;
								CrossProduct3D(&b1Offset, &OtherBondVector, &cross);
								Normalize3D(&cross);
								CrossProduct3D(&b1Offset, &cross, &OtherBondVector);
								v2 = b1Offset*-0.5 + OtherBondVector*-0.866025;
								v3 = b1Offset*-0.5 + OtherBondVector*0.866025;
							}
						}
					}
					if (bonds.size() <= 1) {
						addSite(v2, 2);
					}
				}
				if (lpCount < 1) {
					addSite(v3, 3);
				}
			}
			break;

		case 4:
			if (bonds.size() == 0) {
				CPoint3D v(0.0f, 1.0f, 0.0f);
				addSite(v, 1);
			}
			if (lpCount < 3) {

				// If three bonds are already formed, we calculate the fourth
				// as the sum of the three, inverted.
				if (bonds.size() == 3) {
					//obtain the bond vector by summing the bond vectors, normalize and invert
					CPoint3D sum(0.0,0.0,0.0), temp, myBonds[3];
					int found=0;
					for (int ib=0; ib<NumBonds; ib++) {
						if (lBonds[ib].Atom1 == iatom) {
							temp = lAtoms[lBonds[ib].Atom2].Position - lAtoms[iatom].Position;
							Normalize3D(&temp);
							myBonds[found] = temp;
							found++;
						} else if (lBonds[ib].Atom2 == iatom) {
							temp = lAtoms[lBonds[ib].Atom1].Position - lAtoms[iatom].Position;
							Normalize3D(&temp);
							myBonds[found] = temp;
							found++;
						}
					}
					CrossProduct3D(&(myBonds[0]),&(myBonds[1]),&sum);
					Normalize3D(&sum);
					float direction = DotProduct3D(&sum,&(myBonds[2]));
					if (direction > 0.0) direction = -1.0;
					else direction = 1.0;
					CrossProduct3D(&(myBonds[1]),&(myBonds[2]),&temp);
					Normalize3D(&temp);
					sum += temp;
					CrossProduct3D(&(myBonds[2]),&(myBonds[0]),&temp);
					Normalize3D(&temp);
					sum += temp;
					Normalize3D(&sum);
					sum *= direction;
					addSite(sum, 4);
				}
				
				// If only one bond is already formed, we calculate the second, third
				// and fourth as ....
				else if (bonds.size() < 2) {
					c = -1.0f/3.0f;	//cos(109.5)
					s = sqrt(1.0f-(c*c)); //sin(109.5)
					b = s * sin(kPi/3.0);
					CPoint3D v2, temp(0.0f, c, s), v3(b, c, -0.5*s), v4(-b, c, -0.5*s);
					Rotate3DOffset(rot,temp,&v2);
					addSite(v2, 2);
					if (lpCount < 2) {
						temp = v3;
						Rotate3DOffset(rot,temp,&v3);
						addSite(v3, 3);
						if (lpCount < 1) {
							temp = v4;
							Rotate3DOffset(rot,temp,&v4);
							addSite(v4, 4);
						}
					}
				}
				
				// If two bonds are already formed, we calculate the 
				// remaining two as ...
				else {
					CPoint3D offset = lAtoms[bonded_atoms[1]].Position - lAtoms[iatom].Position;
					Normalize3D(&offset);
					CPoint3D cross;
					CrossProduct3D(&b1Offset,&offset,&cross);
					offset += b1Offset;
					offset *= -1.0f;
					Normalize3D(&offset);
					Normalize3D(&cross);
					CPoint3D v3t;
					float c2 = cos(0.5*acos(-1.0f/3.0f));	//cos(109.5/2)
					float s2 = sqrt(1.0f-(c2*c2)); //sin(109.5/2)
					v3t = offset*c2 + cross*s2;
					Normalize3D(&v3t);
					addSite(v3t, 3);
					if (lpCount == 0) {
						v3t = offset*c2 - cross*s2;
						Normalize3D(&v3t);
						addSite(v3t, 4);
					}
				}
			}
			break;

		case 5:
			// Here axial and equitorial sites are different. LPs should go in
			// axial sites first.
			// Hmm... Unclear why the previous comment was made. LPs prefer to be as far from other
			// items as possible so should be in equitorial positions since axial are 90 degrees from
			// 3 sites while equitorial are 90 degrees from 2 sites and 120 degrees from 2 sites.

			if (bonds.size() == 0) {
				c = sqrtf(3) / 2.0f;
				CPoint3D axial(0.0f, 1.0f, 0.0f);
				CPoint3D equat1(0.0f, 0.0f, -1.0f);
				CPoint3D equat2(c, 0.0f, 0.5f);
				CPoint3D equat3(-c, 0.0f, 0.5f);

				addSite(axial, 4);
				if (lpCount < 4) {
					addSite(axial * -1.0f, 5);
					if (lpCount < 3) {
						addSite(equat1, 1);
						if (lpCount < 2) {
							addSite(equat2, 2);
							if (lpCount < 1) {addSite(equat3, 3);}
						}
					}
				}
			}
			
			else if (bonds.size() == 1) {

				CPoint3D equat1;
				CPoint3D equat2;
				CPoint3D equat3;
				Matrix4D rotate_mat;

				OrthoVector(vecs[0], equat1);
				RotateAroundAxis(rotate_mat, vecs[0], 120.0f);
				Rotate3DPt(rotate_mat, equat1, &equat2);
				Normalize3D(&equat2);
				equat3 = (equat1 + equat2) * -1.0f;
				Normalize3D(&equat3);

				addSite(vecs[0] * -1.0f, 5);
				if (lpCount < 3) {
					addSite(equat1, 1);
					if (lpCount < 2) {
						addSite(equat2, 2);
						if (lpCount < 1) {addSite(equat3, 3);}
					}
				}
			}

			else if (bonds.size() == 2) {

				float dot = DotProduct3D(&vecs[0], &vecs[1]);

				// If the two vectors are close to orthogonal, we assume the
				// primary bond is axial and the secondary equitorial.
				if (fabs(dot) < 0.25f) {
					Matrix4D rotate_mat;
					CPoint3D equat2;
					CPoint3D equat3;
					
					if (lpCount < 3) {
						addSite(vecs[0] * -1.0f, 5);
						if (lpCount < 2) {
							RotateAroundAxis(rotate_mat, vecs[0], 120.0f);
							Rotate3DPt(rotate_mat, vecs[1], &equat2);
							Normalize3D(&equat2);
							equat3 = (vecs[1] + equat2) * -1.0f;
							Normalize3D(&equat3);

							addSite(equat2, 2);
							if (lpCount < 1) {addSite(equat3, 3);}
						}
					}
				} else {
					if (lpCount < 3) {
						CPoint3D equat1;
						CPoint3D equat2;
						CPoint3D equat3;
						Matrix4D rotate_mat;
						
						OrthoVector(vecs[0], equat1);
						RotateAroundAxis(rotate_mat, vecs[0], 120.0f);
						Rotate3DPt(rotate_mat, equat1, &equat2);
						Normalize3D(&equat2);
						equat3 = (equat1 + equat2) * -1.0f;
						Normalize3D(&equat3);
					
						addSite(equat1, 1);
						if (lpCount < 2) {
							addSite(equat2, 2);
							if (lpCount < 1) {addSite(equat3, 3);}
						}
					}
				}
			}

			else if (bonds.size() == 3) {

				float dot12 = DotProduct3D(&vecs[0], &vecs[1]);
				float dot13 = DotProduct3D(&vecs[0], &vecs[2]);
				float dot23 = DotProduct3D(&vecs[1], &vecs[2]);

				// Two vectors are opposite, meaning two are axial.
				if (dot12 < -0.75 || dot13 < -0.75f || dot23 < -0.75f) {

					CPoint3D cross1;
					CPoint3D cross2;
					CPoint3D equat2;
					CPoint3D equat3;
					int axial_id=0;
					int equat_id=1;
					Matrix4D rotate_mat;

					if (dot12 < -0.75) {
						axial_id = 0;
						equat_id = 2;
					} else if (dot13 < -0.75f) {
						axial_id = 0;
						equat_id = 1;
					} else if (dot23 < -0.75f) {
						axial_id = 1;
						equat_id = 0;
					}

					CrossProduct3D(&vecs[axial_id], &vecs[equat_id], &cross1);
					CrossProduct3D(&cross1, &vecs[equat_id], &cross2);
					Normalize3D(&cross2);

					RotateAroundAxis(rotate_mat, cross2, 120.0f);
					Rotate3DPt(rotate_mat, vecs[equat_id], &equat2);
					equat3 = (equat2 + vecs[equat_id]) * -1.0f;
					// Don't need to normalize equat3 since it is by
					// construction.

					addSite(equat2, 4);
					if (lpCount < 1) {addSite(equat3, 5);}
				}

				else if (fabs(dot12) < 0.25f || fabs(dot13) < 0.25f ||
						 fabs(dot23) < 0.25f) {

					int axial_id=0;
					int equat1_id=1;
					int equat2_id=2;

					if (fabs(dot12) < 0.25) {
						equat1_id = 2;
						if (fabs(dot13) < 0.25f) {
							axial_id = 0;
							equat2_id = 1;
						} else {
							axial_id = 1;
							equat2_id = 0;
						}
					} else if (fabs(dot13) < 0.25f) {
						equat1_id = 1;
						if (fabs(dot12) < 0.25f) {
							axial_id = 0;
							equat2_id = 2;
						} else {
							axial_id = 2;
							equat2_id = 0;
						}
					} else if (fabs(dot23) < 0.25f) {
						equat1_id = 0;
						if (fabs(dot13) < 0.25f) {
							axial_id = 2;
							equat2_id = 1;
						} else {
							axial_id = 1;
							equat2_id = 2;
						}
					}

					CPoint3D cross;
					CPoint3D equat3;

					CrossProduct3D(&vecs[equat1_id], &vecs[equat2_id], &cross);
					Normalize3D(&cross);
					if (DotProduct3D(&cross, &vecs[axial_id]) > 0.0f) {
						cross *= -1.0f;
					}

					equat3 = (vecs[equat1_id] + vecs[equat2_id]) * -1.0f;
					Normalize3D(&equat3);

					addSite(cross, 5);
					if (lpCount < 1) {addSite(equat3, 4);}
				}

				else {
					CPoint3D cross;

					CrossProduct3D(&vecs[0], &vecs[1], &cross);
					Normalize3D(&cross);

					addSite(cross, 4);
					if (lpCount < 1) {addSite(cross * -1.0f, 5);}
				}

			}

			else if (bonds.size() == 4) {

				float dot_ij;
				bool is_axial = false;
				bool is_equatorial;
				int ii, jj;

				for (ii = 0; ii < 4; ii++) {
					is_equatorial = false;
					for (jj = 0; jj < 4; jj++) {
						if (ii == jj) continue;

						dot_ij = DotProduct3D(&vecs[ii], &vecs[jj]);

						// Vector has an antiparallel mate, so we can't stop
						// now.
						if (dot_ij < -0.75) {
							is_axial = true;
							break;
						}
						
						// Vector has a non-orthogonal mate (which must also
						// be non-antiparallel if we got here), so it can't
						// be an axial vector.
						else if (fabs(dot_ij) > 0.25) {
							is_equatorial = true;
							break;
						}
					}

					if (is_axial) {
						CPoint3D equat3;
						int ids[4] = {0, 1, 2, 3};
						int tmp;
						tmp = ids[0]; ids[0] = ii; ids[ii] = tmp;
						tmp = ids[1]; ids[1] = jj; ids[jj] = tmp;
						equat3 = (vecs[ids[2]] + vecs[ids[3]]) * -1.0f;
						Normalize3D(&equat3);
						addSite(equat3, 5);
						break;
					} else if (!is_equatorial) {
						addSite(vecs[i] * -1.0f, 5);
						break;
					}
				}

				if (!is_axial && is_equatorial) {
					CPoint3D cross;
					CrossProduct3D(&vecs[0], &vecs[1], &cross);
					Normalize3D(&cross);
					addSite(cross, 5);
				}
			}

			break;
		case 6:

			if (bonds.size() == 0) {
				CPoint3D e1(1.0f, 0.0f, 0.0f);
				CPoint3D e2(0.0f, 1.0f, 0.0f);
				CPoint3D e3(0.0f, 0.0f, 1.0f);

				addSite(e1, 1);
				if (lpCount < 5) {
					addSite(e1 * -1.0f, 2);
					if (lpCount < 4) {
						addSite(e2, 3);
						if (lpCount < 3) {
							addSite(e2 * -1.0f, 4);
							if (lpCount < 2) {
								addSite(e3, 5);
								if (lpCount < 1) {addSite(e3 * -1.0f, 6);}
							}
						}
					}
				}
			}

			else if (bonds.size() == 1) {
				CPoint3D ortho;
				CPoint3D cross;

				OrthoVector(vecs[0], ortho);
				CrossProduct3D(&vecs[0], &ortho, &cross);

				addSite(vecs[0] * -1.0f, 2);
				if (lpCount < 4) {
					addSite(ortho, 3);
					if (lpCount < 3) {
						addSite(ortho * -1.0f, 4);
						if (lpCount < 2) {
							addSite(cross, 5);
							if (lpCount < 1) {addSite(cross * -1.0f, 6);}
						}
					}
				}
			}

			else if (bonds.size() == 2) {

				// Use their dot product to determine if they're orthogonal or
				// otherwise.
				float dot = DotProduct3D(&vecs[0], &vecs[1]);

				// If the two existing bonds are closer to being orthogonal
				// than parallel (or antiparallel), then we have four bonds
				// to compute.  One bond will be the inverse of the primary
				// bond, two will be the cross product and its inverse of the
				// two bonds, and the fourth will be another cross product, 
				// this time using the primary bond and the first cross
				// product.  It might make more sense to use the inverse of
				// the secondary bond instead, but doing it this way makes at
				// least 5 of the 6 bonds octahedrally aligned.
				if (fabs(dot) < 0.7f) {
					CPoint3D cross;
					CPoint3D cross2;
					CrossProduct3D(&vecs[0], &vecs[1], &cross);
					Normalize3D(&cross);
					CrossProduct3D(&vecs[0], &cross, &cross2);
					Normalize3D(&cross2);

					if (DotProduct3D(&cross2, &vecs[1]) > 0.0f) {
						cross2 *= -1.0f;
					}

					addSite(vecs[0] * -1.0f, 3);
					if (lpCount < 3) {
						addSite(cross2, 4);
						if (lpCount < 2) {
							addSite(cross, 5);
							if (lpCount < 1) {addSite(cross * -1.0f, 6);}
						}
					}
				}

				// Otherwise, the two existing bonds must be antiparallel.
				// In that case, we calculate the other four bonds like so:
				// one bond is chosen from the many that are orthogonal to
				// the primary bond, the next is its inverse, and the last
				// two are the crossproduct and its inverse of the primary
				// bond and its orthogonal mate.
				else {
					CPoint3D ortho;
					CPoint3D cross;

					OrthoVector(vecs[0], ortho);
					CrossProduct3D(&vecs[0], &ortho, &cross);
					Normalize3D(&cross);

					addSite(ortho, 3);
					if (lpCount < 3) {
						addSite(ortho * -1.0f, 4);
						if (lpCount < 2) {
							addSite(cross, 5);
							if (lpCount < 1) {addSite(cross * -1.0f, 6);}
						}
					}
				}

			}

			else if (bonds.size() == 3) {

				float dot12 = DotProduct3D(&vecs[0], &vecs[1]);
				float dot13 = DotProduct3D(&vecs[0], &vecs[2]);
				float dot23 = DotProduct3D(&vecs[1], &vecs[2]);

				// If all three vectors are close to pairwise orthogonal, then
				// they form a basis.  Unfortunately, they may not be exactly
				// independent.  Since we want to suggest orthogonal sites, we
				// choose the primary vector's inverse as the first site.  The
				// second is calculated as the cross product of the primary
				// and secondary bonds, and the third is the cross product of
				// the primary bond and the first cross product.  This makes
				// all three orthogonal.
				if (fabs(dot12) < 0.7f && fabs(dot13) < 0.7f &&
					fabs(dot23) < 0.7f) {

					CPoint3D cross1, cross2;
					CrossProduct3D(&vecs[0], &vecs[1], &cross1);
					Normalize3D(&cross1);
					CrossProduct3D(&vecs[0], &cross1, &cross2);
					Normalize3D(&cross2);

					// The cross products should point in the opposite
					// direction of the existing bonds, so we may need to
					// flip them since they can end up coincident with them.
					if (DotProduct3D(&cross1, &vecs[2]) > 0.0f) {
						cross1 = cross1 * -1.0f;
					}

					if (DotProduct3D(&cross2, &vecs[1]) > 0.0f) {
						cross2 = cross2 * -1.0f;
					}

					addSite(vecs[0] * -1.0f, 4);
					if (lpCount < 2) {
						addSite(cross1, 5);
						if (lpCount < 1) {addSite(cross2, 6);}
					}
				}

				// Otherwise, two of the three bonds are antiparallel.  In this
				// case, we figure out which bond doesn't have an inverse and
				// one that does.  The first suggested bond is the inverse of
				// the unopposed bond, and the second and third are the cross
				// product and its inverse of the unpaired bond and one of the
				// paired bonds.
				else {
					CPoint3D paired_vec;
					CPoint3D ortho_vec;

					if (dot12 < -0.7f) {
						paired_vec = vecs[0];
						ortho_vec = vecs[2];
					} else if (dot13 < -0.7f) {
						paired_vec = vecs[0];
						ortho_vec = vecs[1];
					} else {
						paired_vec = vecs[2];
						ortho_vec = vecs[0];
					}

					CPoint3D cross;
					CrossProduct3D(&paired_vec, &ortho_vec, &cross);
					Normalize3D(&cross);

					addSite(ortho_vec * -1.0f, 4);
					if (lpCount < 2) {
						addSite(cross, 5);
						if (lpCount < 1) {addSite(cross * -1.0f, 6);}
					}
				}

			}

			else if (bonds.size() == 4) {

				int ii, jj;
				int nuninverted = 0;
				int uninverted[2];
				int ortho1 = -1, ortho2 = -1;
				bool has_no_inverse;

				for (ii = 0; ii < 4; ii++) {
					has_no_inverse = true;
					for (jj = 0; jj < 4; jj++) {
						if (ii != jj) {
							if (DotProduct3D(&vecs[ii], &vecs[jj]) < -0.7f) {
								has_no_inverse = false;
								break;
							} else {
								ortho1 = ii;
								ortho2 = jj;
							}
						}
					}
					if (has_no_inverse) {
						uninverted[nuninverted] = ii;
						nuninverted++;
					}
				}

				if (nuninverted == 2) {
					addSite(vecs[uninverted[0]] * -1.0f, 5);
					if (lpCount == 0) {addSite(vecs[uninverted[1]] * -1.0f, 6);}
				}
				
				else {
					CPoint3D cross;
					CrossProduct3D(&vecs[ortho1], &vecs[ortho2], &cross);
					Normalize3D(&cross);

					addSite(cross, 5);
					if (lpCount == 0) {addSite(cross * -1.0f, 6);}
				}

			}

			else if (bonds.size() == 5) {

				int ii, jj;
				bool has_no_inverse;

				// If there isn't an uninverted bond, just go opposite the
				// primary bond.
				int uninverted = 0;

				for (ii = 0; ii < 5; ii++) {
					has_no_inverse = true;
					for (jj = 0; jj < 5; jj++) {
						if (ii != jj) {
							if (DotProduct3D(&vecs[ii], &vecs[jj]) < -0.7f) {
								has_no_inverse = false;
								break;
							}
						}
					}
					if (has_no_inverse) {
						uninverted = ii;
						break;
					}
				}

				addSite(vecs[uninverted] * -1.0f, 6);
			}

			break;
	}

	return sites;
}

std::optional<CPoint3D> SceneBuilder::BondSiteDirection(const Frame & frame, long atomIndex,
														int site) {
	for (const BondSite & candidate : BondSiteDirections(frame, atomIndex)) {
		if (candidate.site == site) return candidate.direction;
	}
	return std::nullopt;
}
