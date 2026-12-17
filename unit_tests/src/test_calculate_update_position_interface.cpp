/*! \file test_calculate_update_position_interface.cpp
 *
 * ### Unit test for src/trajectory_functions/calculate_update_position_interface.cpp
 *
 * The function under test is
 *
 *.     Coord calculate_update_position_interface(const Complex& targCom, const Coord ifacecrds) //
 * iface is cardesian coords
 *
 *   This routine takes in a single element of the Complex array. It also takes in a set of
 * coordinates for that complex. It uses the translational and rotational update to create a final
 * set of coordinates for the interface and the Complex element.
 *
 *   If the translational motion is <tol, it returns the same final crds as it read in.
 * <What the routine does, in prose. Name the distinct code paths and say
 *  which ones the tests below reach.>
 *
 * <Any precondition the tests have to satisfy, e.g. "Every test builds a
 *  complete two-molecule system so that no member read by the routine is
 *  left uninitialized.">
 */

#include "boundary_conditions/reflect_functions.hpp"
#include "reactions/association/functions_for_spherical_system.hpp"
#include "trajectory_functions/trajectory_functions.hpp"

#include <gtest/gtest.h>  // then gtest

#include <cmath>  // then std, alphabetical
#include <iostream>
#include <vector>

namespace {

// -----------------------------------------------------------------------------
// Fixed indices / sizes / tolerances shared by all tests in this file.
// -----------------------------------------------------------------------------
constexpr double kPfxTol = 1e-9;
constexpr int kPfxProtMolIdx = 0;  //!< moleculeList index of the protein
/*! \brief Construct a very small molecule that is part of a complex.
 *
 * The molecule has a single interface located at the same point as its
 * center of mass, which keeps geometry simple for the boundary check.
 *
 * \param[in] com The center-of-mass coordinate to assign.
 * \return A Molecule ready to be placed into a moleculeList.
 */
Molecule cupi_make_molecule(const Coord& com, const Coord& ifacePos) {
  Molecule mol;
  mol.comCoord = com;

  // Give the molecule a single interface coincident with the COM.
  Molecule::Iface iface;
  iface.coord = ifacePos;
  mol.interfaceList.clear();
  mol.interfaceList.push_back(iface);

  // The molecule belongs to complex index 0.
  mol.myComIndex = 0;
  return mol;
}

/*! \brief Build a Complex that owns a single member molecule (index 0). */
Complex cupi_make_complex(const Coord& com) {
  Complex targCom;
  targCom.comCoord = com;

  // Diffusion constants (used only when the move must be resampled).
  targCom.D.x = 1.0;
  targCom.D.y = 1.0;
  targCom.D.z = 1.0;
  targCom.Dr.x = 0.01;
  targCom.Dr.y = 0.01;
  targCom.Dr.z = 0.01;

  // No initial rotation, no initial translation.
  //   targCom.trajTrans.x = trajTrans.x;
  //   targCom.trajTrans.y = trajTrans.y;
  //   targCom.trajTrans.z = trajTrans.z;
  //   targCom.trajRot.x = trajRot.x;
  //   targCom.trajRot.y = trajRot.y;
  //   targCom.trajRot.z = trajRot.z;
  // The single member molecule lives at moleculeList index 0.
  targCom.memberList.clear();
  targCom.memberList.push_back(0);

  // Not restricted to a 2D surface.
  targCom.OnSurface = true;

  return targCom;
}

}  // namespace

// -----------------------------------------------------------------------------
// Test 1: If translational update: targCOM.trajTrans is zero, it returns the same coordinates as it
// read in.
// -----------------------------------------------------------------------------
void cupi_coordinates_unchanged_below_tol_translation() {
  std::cerr << "\n[TEST] cupi_coordinates_unchanged_with_zero_translation\n"
            << "  Source file:   src/trajectory_functions/calculate_update_position_interface.cpp\n"
            << "  Function:      calculate_update_position_interface()\n"
            << "  Scenario:      before and after coordinates are bitwise identical\n"
            << "  Pass criteria: \n";

  // Arrange: build a fully initialized system.
  // Place the complex at the origin - deep inside the box.
  double R = 50.0;  // sphere radius
  double pos = R / sqrt(2.0);
  Complex targCom = cupi_make_complex(Coord{pos, pos, 0.0});
  std::vector<Molecule> moleculeList{cupi_make_molecule(
      Coord{pos, pos, 1e-6}, Coord{pos, pos, 1e-6})};  // same position for COM and interface

  // Give it a tiny displacement that will not have a magnitude > tol. Tol=1e-14.
  targCom.trajTrans.x = -1e-15;
  targCom.trajTrans.y = 1e-15;
  targCom.trajTrans.z = 0;

  const double origX = targCom.trajTrans.x;
  const double origY = targCom.trajTrans.y;
  const double origZ = targCom.trajTrans.z;
  // define the coordinates of the interface

  Coord finalcrds;
  // these are the interface coordinates of the first molecule, at its first interface
  Coord ifacecrds = moleculeList[0].interfaceList[0].coord;
  std::cerr << "  Calling calculate_update_position_interface()...\n";
  finalcrds = calculate_update_position_interface(targCom, ifacecrds);

  // Assert, with a message on every check.
  EXPECT_DOUBLE_EQ(finalcrds.x, ifacecrds.x)
      << "coordinates must be unchanged when translational displacement is below tol.";
  EXPECT_DOUBLE_EQ(finalcrds.y, ifacecrds.y)
      << "coordinates must be unchanged when translational displacement is below tol.";
  EXPECT_DOUBLE_EQ(finalcrds.z, ifacecrds.z)
      << "coordinates must be unchanged when translational displacement is below tol.";
}

void cupi_coordinates_correctly_translate_with_rotation_0() {
  std::cerr
      << "\n[TEST] cupi_coordinates_correctly_translate_with_rotation_0\n"
      << "  Source file:   src/trajectory_functions/calculate_update_position_interface.cpp\n"
      << "  Function:      calculate_update_position_interface()\n"
      << "  Scenario:      before and after coordinates translate correctly but do not rotate\n"
      << "  Pass criteria: \n";

  double R = 50.0;  // sphere radius
  double pos = R / sqrt(2.0);
  Complex targCom = cupi_make_complex(Coord{pos, pos, 0.0});
  std::vector<Molecule> moleculeList{cupi_make_molecule(
      Coord{pos, pos, 0}, Coord{pos - 2, pos, 0})};  // same position for COM and interface

  targCom.trajRot.x = 0;  // dangle is 0; no rotation

  targCom.trajTrans.x = 1.0;
  targCom.trajTrans.y = 1.0;
  targCom.trajTrans.z = 0.0;

  // plan: have it calculate the right answer from translate so we can then plug that into the test
  // and check that they are equal and then we do the same for translate + rotate

  Coord ifacecrds = moleculeList[0].interfaceList[0].coord;

  std::cerr.precision(16);
  std::cerr << "targCom: " << targCom.comCoord.x << ", " << targCom.comCoord.y << ", " << targCom.comCoord.z << std::endl;
  std::cerr << "targCom.trajRot: " << targCom.trajRot.x << ", " << targCom.trajRot.y << ", " << targCom.trajRot.z << std::endl;
  std::cerr << "targCom.numberOfComplexes: " << targCom.numberOfComplexes << std::endl;
  std::cerr << "targCom.currNumberComTypes: " << targCom.currNumberComTypes << std::endl;
  std::cerr << "targCom.currNumberMolTypes: " << targCom.currNumberMolTypes << std::endl;

  std::cerr << "ifacecrds: " << ifacecrds.x << ", " << ifacecrds.y << ", " << ifacecrds.z << std::endl;

  Coord finalcrds = calculate_update_position_interface(targCom, ifacecrds);

//   std::cerr << "finalcrds: " << finalcrds.x << " " << finalcrds.y << " " << finalcrds.z << std::endl;

  Coord rightAnswer{34.94112549695428, 34.94112549695428, 0.0};

  EXPECT_DOUBLE_EQ(finalcrds.x,rightAnswer.x) << "finalcrds.x must equal pre-calculated correct answer: "
                                              << rightAnswer.x << std::endl;
  EXPECT_DOUBLE_EQ(finalcrds.y,rightAnswer.y) << "finalcrds.y must equal pre-calculated correct answer: "
                                              << rightAnswer.y << std::endl;
  EXPECT_DOUBLE_EQ(finalcrds.z,rightAnswer.z) << "finalcrds.z must equal pre-calculated correct answer: "
                                              << rightAnswer.z << std::endl;
}

// -----------------------------------------------------------------------------
// GoogleTest wrappers. Each scenario is reported separately, and because the
// helpers use EXPECT_* (not ASSERT_*) every test runs to completion even when
// one check fails.
// -----------------------------------------------------------------------------
TEST(CalculateUpdatePositionInterface, BelowTolTranslationLeavesCrdsUnchanged) {
  cupi_coordinates_unchanged_below_tol_translation();
}
TEST(CalculateUpdatePositionInterface, TranslationNoRotation) {
  cupi_coordinates_correctly_translate_with_rotation_0();
}
// TEST(PfxSuiteName, SecondScenario) { test_pfx_second_scenario(); }