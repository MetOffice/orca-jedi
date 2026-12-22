/*
 * (C) Copyright 2026 Met Office
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "oops/base/ModelBase.h"
#include "oops/base/ModelSpaceCovarianceBase.h"
#include "oops/interface/ErrorCovariance.h"
#include "oops/interface/Model.h"

#include "orca-jedi/errorcovariance/ErrorCovariance.h"
#include "orca-jedi/utilities/OrcaModelTraits.h"
#include "orca-jedi/model/Model.h"

namespace orcamodel {

void OrcaModelTraits::registerCovariances() {
  static oops::CovarMaker<OrcaModelTraits,
                          oops::ErrorCovariance<OrcaModelTraits, ErrorCovariance> >
    makerCovar_("ORCAstatic");
}

void OrcaModelTraits::registerModels() {
  static oops::ModelMaker<OrcaModelTraits,
                          oops::interface::Model<OrcaModelTraits, orcamodel::Model> >
    makerOrcaModel_("OrcaModel");
}

}  // namespace orcamodel
