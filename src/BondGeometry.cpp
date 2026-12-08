#include "molmodel/internal/bondGeometry.h"

namespace SimTK {

/*
    Dihedral angles are define in terms of four atomic positions

    1
    \
        \
        2------3
                \
                \
                4

    calcDihedralAngle returns a dihedral angle in radians, 
    in the range (-Pi, Pi]
    given three unit vectors
    pointing in the direction of the 1->2 axis, the 2->3 axis, and the 3->4 axis, respectively.
    The answer is unchanged if the order of atoms is reversed from (1,2,3,4) to (4,3,2,1)
    This method can be used as a helper method for dihedral angles express using either 4 atomic
    location, or two bond center orientations.
*/
// Angle calcDihedralAngle(const UnitVec3& bond12, const UnitVec3& bond23, const UnitVec3& bond34)
// {
//     // 12 and 34 vectors must not be colinear with 23
//     assert( dot (bond12, bond23) < 0.999 );
//     assert( dot (bond12, bond23) > -0.999 );
//     assert( dot (bond23, bond34) < 0.999 );
//     assert( dot (bond23, bond34) > -0.999 );
//     // Normal vectors to the junctions
//     UnitVec3 n1(bond12 % bond23);
//     UnitVec3 n2(bond23 % bond34);
//     Real cosAngle = dot(n1, n2);
//     // Sometimes roundoff gives an proposed cosine a smidgen over 1.0
//     assert(cosAngle < 1.1);
//     assert(cosAngle > -1.1);
//     if (cosAngle > 1.0) cosAngle = 1.0;
//     if (cosAngle < -1.0) cosAngle = -1.0;
//     Angle nominalDihedralAngle = std::acos( cosAngle );
//     // Determine sign
//     if (dot(n1, bond34) < 0) nominalDihedralAngle *= -1;
//     // avoid NaN-ish values
//     assert( nominalDihedralAngle > -4);
//     assert( nominalDihedralAngle < 4);
//     assert( ! (nominalDihedralAngle > 4) );
//     assert( ! (nominalDihedralAngle < -4) );
//     return nominalDihedralAngle;
// }
// Angle calcDihedralAngle(const Vec3& atomPos1, const Vec3& atomPos2, const Vec3& atomPos3, const Vec3& atomPos4)
// {
//     UnitVec3 bond12(atomPos2 - atomPos1);
//     UnitVec3 bond23(atomPos3 - atomPos2);
//     UnitVec3 bond34(atomPos4 - atomPos3);
//     return calcDihedralAngle(bond12, bond23, bond34);
// }

namespace { // Copilot uses atan2 instead of cos
inline Angle calcDihedralFromAxisAndBonds(
        const Vec3& b12, const UnitVec3& u23, const Vec3& b34) {
    if (!b12.isFinite() || !u23.isFinite() || !b34.isFinite()) {
        std::cerr << "[WARNING] SimTK::calcDihedralAngle(): "
                  << "non-finite bond vector; returning NaN.\n";
        return SimTK::NaN;
    }

    const Real epsSq = SimTK::square(SimTK::SignificantReal);
    const Real b12Sq = b12.normSqr();
    const Real b34Sq = b34.normSqr();
    if (b12Sq <= epsSq || b34Sq <= epsSq) {
        std::cerr << "[WARNING] SimTK::calcDihedralAngle(): "
                  << "outer bond has near-zero length; returning NaN.\n";
        return SimTK::NaN;
    }

    const Vec3 m1 = b12 % u23;
    const Vec3 m2 = u23 % b34;
    const Real m1Sq = m1.normSqr();
    const Real m2Sq = m2.normSqr();

    const bool col12 = (m1Sq <= epsSq * b12Sq);
    const bool col34 = (m2Sq <= epsSq * b34Sq);
    if (col12 || col34) {
        // dot < 0 means bond angle ~0 deg (folded back onto central bond);
        // dot > 0 means bond angle ~180 deg (linear group, torsion arbitrary).
        if ((col12 && dot(b12, u23) < 0) || (col34 && dot(u23, b34) < 0)) {
            std::cerr << "[WARNING] SimTK::calcDihedralAngle(): "
                      << "0-degree folded-back collinear bonds; returning NaN.\n";
            return SimTK::NaN;
        }
        std::cerr << "[WARNING] SimTK::calcDihedralAngle(): "
                  << "180-degree linear bond(s); returning 0.\n";
        return Angle(0);
    }

    Angle angle = std::atan2(dot(u23, m1 % m2), dot(m1, m2));
    if (angle <= -SimTK::Pi)
        angle = SimTK::Pi;
    return angle;
}
} // namespace

Angle calcDihedralAngle(
        const UnitVec3& bond12, const UnitVec3& bond23, const UnitVec3& bond34) {
    return calcDihedralFromAxisAndBonds(
        bond12.asVec3(), bond23, bond34.asVec3());
}

Angle calcDihedralAngle(
        const Vec3& atomPos1, const Vec3& atomPos2,
        const Vec3& atomPos3, const Vec3& atomPos4) {
    if (!atomPos1.isFinite() || !atomPos2.isFinite() ||
        !atomPos3.isFinite() || !atomPos4.isFinite()) {
        std::cerr << "[WARNING] SimTK::calcDihedralAngle(): "
                  << "non-finite atom position; returning NaN.\n";
        return SimTK::NaN;
    }

    const Vec3 b23 = atomPos3 - atomPos2;
    const Real b23Norm = b23.norm();
    if (b23Norm <= SimTK::SignificantReal) {
        std::cerr << "[WARNING] SimTK::calcDihedralAngle(): "
                  << "central bond (atomPos2 -> atomPos3) has near-zero length; returning NaN.\n";
        return SimTK::NaN;
    }

    const UnitVec3 u23(b23 / b23Norm, true);
    return calcDihedralFromAxisAndBonds(
        atomPos2 - atomPos1, u23, atomPos4 - atomPos3);
}

} // namespace SimTK



