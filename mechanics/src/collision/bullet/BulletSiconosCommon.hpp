// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

/** \file BulletSiconosCommon.hpp
    Library of function to convert between siconos or boost quaternions and bullet vector
    Note: these functions are in addition of those of RotationQuaternion.hpp (kernel)
*/

#ifndef BulletSiconosCommon_hpp
#define BulletSiconosCommon_hpp

#include <boost/math_fwd.hpp>  // for quaternion

#include "BulletDeclarations.h"  // for btVector3
#include "SiconosVector.hpp"

namespace siconos::collision::bullet {

void copyQuatPos(const btVector3& from, boost::math::quaternion<double>& to);

void copyBtVector3(const btVector3& from, siconos::algebra::SiconosVector3& to);

void copyQuatPos2d(const btVector3& from, boost::math::quaternion<double>& to);

void copyBtVector32d(const btVector3& from, siconos::algebra::SiconosVector2& to);

/** build a Bullet vector from the double values of Siconos.
 *
 *  The scalar type of Bullet, btScalar, is float or double (BT_USE_DOUBLE_PRECISION) depending
 * on the installed library: the values given to Bullet are always converted to btScalar, never
 * to float.
 */
btVector3 toBtVector3(double x, double y, double z);

/** build a Bullet quaternion from the double values of Siconos, see toBtVector3().
 *  \warning Bullet order: the scalar part w is the last argument. */
btQuaternion toBtQuaternion(double x, double y, double z, double w);

}  // namespace siconos::collision::bullet
#endif
