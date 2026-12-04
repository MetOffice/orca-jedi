#
# (C) British Crown Copyright 2026 Met Office
#

include_directories( ${CMAKE_CURRENT_SOURCE_DIR} )

list( APPEND oops_orcamodel_src_files
errorcovariance/ErrorCovariance.cc
errorcovariance/ErrorCovariance.h
geometry/GeometryParameters.h
geometry/Geometry.h
geometry/Geometry.cc
interpolator/InterpolatorParameters.h
interpolator/Interpolator.h
interpolator/Interpolator.cc
increment/Increment.cc
increment/Increment.h
linearmodel/LinearModel.h
model/ModelBiasCovariance.h
model/ModelBias.h
model/ModelBiasIncrement.h
model/Model.h
state/State.h
state/State.cc
nemo_io/NemoFieldReader.h
nemo_io/NemoFieldReader.cc
nemo_io/NemoFieldWriter.h
nemo_io/NemoFieldWriter.cc
nemo_io/AtlasIndex.h
nemo_io/NetCDFUtil.h
nemo_io/SlabDecomposition.h
nemo_io/IoBackend.h
nemo_io/IoPool.h
nemo_io/IoPool.cc
nemo_io/Redistributor.h
nemo_io/Redistributor.cc
nemo_io/ParallelNetCDFBackend.h
nemo_io/ParallelNetCDFBackend.cc
nemo_io/ReadServer.h
nemo_io/ReadServer.cc
nemo_io/WriteServer.h
nemo_io/WriteServer.cc
utilities/OrcaModelTraits.cc
utilities/OrcaModelTraits.h
utilities/Types.h
utilities/IOUtils.h
utilities/IOUtils.cc
utilities/MaskUtils.h
utilities/MaskUtils.cc
utilities/ModelData.h
utilities/ModelData.cc
variablechanges/VariableChangeParameters.h
variablechanges/VariableChange.h
variablechanges/LinearVariableChange.h
variablechanges/LinearVariableChange.cc
variablechanges/LinearVariableChangeParameters.h
regridder/Regridder.h
regridder/Regridder.cc
regridder/SourceExtender.h
regridder/SourceExtender.cc
)



ecbuild_add_library( TARGET   orcamodel
                     SOURCES  ${oops_orcamodel_src_files}
                     PUBLIC_LIBS  oops saber ufo atlas atlas-orca eckit netcdf
                     INSTALL_HEADERS LISTED
                     LINKER_LANGUAGE ${OOPS_LINKER_LANGUAGE}
                    )
                  #target_link_libraries( orcamodel PUBLIC MPI::MPI_Fortran MPI::MPI_CXX )
target_link_libraries( orcamodel PUBLIC NetCDF::NetCDF_C MPI::MPI_CXX)
target_include_directories(orcamodel PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/src>
                                            $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
