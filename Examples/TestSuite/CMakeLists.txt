###############################################################################
###############################################################################
## MakeTestDriverFromANTSbinary
## For tools made with the slicer execution model,
## This macro will build a test driver that adds the
## --compare
## --compareIntensityTolerance
## --compareRadiusTolerance
## --compareNumberOfPixelsTolerance
## to the SEM tools.
macro(MakeTestDriverFromANTSbinary ANTSbinaryName ANTSbinaryTestSourceName ANTS_FUNCTION_NAME)

  set(CMAKE_TESTDRIVER_BEFORE_TESTMAIN "#include \"itkTestDriverBeforeTest.inc\"")
  set(CMAKE_TESTDRIVER_AFTER_TESTMAIN "#include \"itkTestDriverAfterTest.inc\"")

  set(ANTS_FUNCTION_NAME ${ANTS_FUNCTION_NAME})
  configure_file( template_for_executableTestWrapper.cxx.in ${ANTSbinaryTestSourceName} )

  include_directories(${ITK_INCLUDE_DIRS})
  create_test_sourcelist(${ANTSbinaryName}   ${ANTSbinaryName}Driver.cxx ${ANTSbinaryTestSourceName}
     EXTRA_INCLUDE itkTestDriverIncludeRequiredIOFactories.h
     FUNCTION  ProcessArgumentsAndRegisterRequiredFactories
     )

  add_executable(${ANTSbinaryName}Driver ${ANTSbinaryName}Driver.cxx ${ANTSbinaryTestSourceName})
  target_link_libraries(${ANTSbinaryName}Driver l_${ANTS_FUNCTION_NAME} )
  set_target_properties(${ANTSbinaryName}Driver PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
    )
endmacro()

#-----------------------------------------------------------------------
# Setup locations to find externally maintained test data.
#-----------------------------------------------------------------------
include(ANTSExternalData)

# Tell ExternalData commands to transform raw files to content links.
set(ExternalData_LINK_CONTENT SHA512)
set(ExternalData_SOURCE_ROOT ${${PROJECT_NAME}_SOURCE_DIR})
include(ExternalData)


# Set testing environment
set(ANTS_TEST_BIN_DIR ${CMAKE_BINARY_DIR}/Examples)

set(TEST_DATA_DIR ${CMAKE_SOURCE_DIR}/TestData)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/TEST_LOCATION)

## Test antsRegistration
##
file(GLOB_RECURSE INCS ${CMAKE_SOURCE_DIR}/Examples/"*.h")

MakeTestDriverFromANTSbinary(antsRegistrationTest antsRegistrationTest.cxx antsRegistration)
MakeTestDriverFromANTSbinary(antsApplyTransformsTest antsApplyTransformsTest.cxx antsApplyTransforms)
MakeTestDriverFromANTSbinary(compareTwoTransformsTest compareTwoTransformsTest.cxx compareTwoTransforms)
MakeTestDriverFromANTSbinary(simpleSynRegistrationTest simpleSynRegistrationTest.cxx simpleSynRegistration)

## Wahba principal-axis rotation regression test: guards the proper
## ants::NearestRotation used by antsAffineInitializer / antsAI. Fixture-free and
## deterministic; would fail on the previous ad-hoc det-correction heuristic.
add_executable(antsWahbaRotationTest antsWahbaRotationTest.cxx)
target_include_directories(antsWahbaRotationTest PRIVATE ${CMAKE_SOURCE_DIR}/Utilities)
target_link_libraries(antsWahbaRotationTest ${ITK_LIBRARIES})
add_test(NAME antsWahbaRotationTest COMMAND antsWahbaRotationTest)

if(TARGET antsApplyTransforms)
  add_test(NAME antsApplyTransformsReferenceImageTest
    COMMAND ${CMAKE_COMMAND}
      -DANTS_APPLY_TRANSFORMS=$<TARGET_FILE:antsApplyTransforms>
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsApplyTransformsReferenceImageTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/antsApplyTransformsReferenceImageTest.cmake)
endif()

## antsAI starts the rigid, similarity and affine searches from the same grid of
## rotations about the center of mass and of translations.
if(TARGET antsAI AND TARGET antsTransformInfo)
  add_test(NAME antsAIStartTransformsTest
    COMMAND ${CMAKE_COMMAND}
      -DANTS_AI=$<TARGET_FILE:antsAI>
      -DANTS_TRANSFORM_INFO=$<TARGET_FILE:antsTransformInfo>
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsAIStartTransformsTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/antsAIStartTransformsTest.cmake)
endif()

## Dense-field registration parameter counts are validated before optimization.
add_executable(antsRegistrationParameterCountTest antsRegistrationParameterCountTest.cxx)
target_link_libraries(antsRegistrationParameterCountTest antsUtilities ${ITK_LIBRARIES})
add_test(NAME antsRegistrationParameterCountTest COMMAND antsRegistrationParameterCountTest)

## Conflicting sampling settings across image metrics in one stage must emit a warning.
add_executable(antsRegistrationMultimetricSamplingTest antsRegistrationMultimetricSamplingTest.cxx)
target_link_libraries(antsRegistrationMultimetricSamplingTest antsUtilities ${ITK_LIBRARIES})
add_test(NAME antsRegistrationMultimetricSamplingTest COMMAND antsRegistrationMultimetricSamplingTest)

## Multi-metric Gaussian/MultiLabel interpolation must use the first metric's fixed-image spacing.
add_executable(antsRegistrationMultimetricInterpolatorSpacingTest antsRegistrationMultimetricInterpolatorSpacingTest.cxx)
target_link_libraries(antsRegistrationMultimetricInterpolatorSpacingTest l_antsRegistration antsUtilities ${ITK_LIBRARIES})
add_test(NAME antsRegistrationMultimetricInterpolatorSpacingTest
  COMMAND antsRegistrationMultimetricInterpolatorSpacingTest
          ${CMAKE_CURRENT_BINARY_DIR}/TEST_LOCATION/antsRegistrationMultimetricInterpolatorSpacingTest)

## Mixed single-mask and [fixed, moving] --masks stages must keep fixed and moving mask lists aligned.
add_executable(antsRegistrationMixedMasksTest antsRegistrationMixedMasksTest.cxx)
target_link_libraries(antsRegistrationMixedMasksTest l_antsRegistration antsUtilities ${ITK_LIBRARIES})
add_test(NAME antsRegistrationMixedMasksTest
  COMMAND antsRegistrationMixedMasksTest
          ${CMAKE_CURRENT_BINARY_DIR}/TEST_LOCATION/antsRegistrationMixedMasksTest)

## antsAI rejects search options that give no search or one that never ends.
if(TARGET antsAI)
  add_test(NAME antsAISearchOptionsTest
    COMMAND ${CMAKE_COMMAND}
      -DANTS_AI=$<TARGET_FILE:antsAI>
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsAISearchOptionsTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/antsAISearchOptionsTest.cmake)
endif()

if(TARGET antsApplyTransforms)
  add_test(NAME antsApplyTransformsTimeSeriesTest
    COMMAND ${CMAKE_COMMAND}
      -DANTS_APPLY_TRANSFORMS=$<TARGET_FILE:antsApplyTransforms>
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsApplyTransformsTimeSeriesTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/antsApplyTransformsTimeSeriesTest.cmake)
endif()

## antsAI -t AlignCentersOfMass / AlignGeometricCenters write the transform at any -c.
if(TARGET antsAI AND TARGET antsTransformInfo)
  add_test(NAME antsAIAlignCentersTest
    COMMAND ${CMAKE_COMMAND}
      -DANTS_AI=$<TARGET_FILE:antsAI>
      -DANTS_TRANSFORM_INFO=$<TARGET_FILE:antsTransformInfo>
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsAIAlignCentersTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/antsAIAlignCentersTest.cmake)
endif()

## Command line parser regression test: an unclosed '[' must raise an error.
add_executable(antsCommandLineParserTest antsCommandLineParserTest.cxx)
target_link_libraries(antsCommandLineParserTest antsUtilities)
add_test(NAME antsCommandLineParserTest COMMAND antsCommandLineParserTest)

## antsAI with Random sampling gives the same transform for the same --random-seed.
if(TARGET antsAI AND TARGET antsTransformInfo)
  add_test(NAME antsAIRandomSamplingSeedTest
    COMMAND ${CMAKE_COMMAND}
      -DANTS_AI=$<TARGET_FILE:antsAI>
      -DANTS_TRANSFORM_INFO=$<TARGET_FILE:antsTransformInfo>
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsAIRandomSamplingSeedTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/antsAIRandomSamplingSeedTest.cmake)
endif()

## antsMotionCorr -w 1 writes float fields; a too-small fixed image gives an error.
if(TARGET antsMotionCorr AND TARGET PrintHeader)
  add_test(NAME antsMotionCorrWriteDisplacementTest
    COMMAND ${CMAKE_COMMAND}
      -DANTS_MOTION_CORR=$<TARGET_FILE:antsMotionCorr>
      -DPRINT_HEADER=$<TARGET_FILE:PrintHeader>
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsMotionCorrWriteDisplacementTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/antsMotionCorrWriteDisplacementTest.cmake)
endif()

## antsAI says why it fails without -v.
if(TARGET antsAI)
  add_test(NAME antsAIErrorMessagesTest
    COMMAND ${CMAKE_COMMAND}
      -DANTS_AI=$<TARGET_FILE:antsAI>
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsAIErrorMessagesTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/antsAIErrorMessagesTest.cmake)
endif()

if(TARGET ResampleImage)
  add_test(NAME ResampleImageInterpolationTest
    COMMAND ${CMAKE_COMMAND}
      -DRESAMPLE_IMAGE=$<TARGET_FILE:ResampleImage>
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/ResampleImageInterpolationTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/ResampleImageInterpolationTest.cmake)
endif()

## ImageMath BlobDetector must run, and give the same blobs, with several threads.
if(TARGET ImageMath)
  add_test(NAME ImageMathBlobDetectorThreadsTest
    COMMAND ${CMAKE_COMMAND}
      -DIMAGE_MATH=$<TARGET_FILE:ImageMath>
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/ImageMathBlobDetectorThreadsTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/ImageMathBlobDetectorThreadsTest.cmake)
endif()

if(TARGET DenoiseImage)
  add_test(NAME DenoiseImageShrinkFactorTest
    COMMAND ${CMAKE_COMMAND}
      -DDENOISE_IMAGE=$<TARGET_FILE:DenoiseImage>
      -DIMAGE_MATH=$<TARGET_FILE:ImageMath>
      -DMEASURE_MIN_MAX_MEAN=$<TARGET_FILE:MeasureMinMaxMean>
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/DenoiseImageShrinkFactorTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/DenoiseImageShrinkFactorTest.cmake)
endif()

## antsAI optimizes each different starting transform once.
if(TARGET antsAI)
  add_test(NAME antsAIUniqueStartsTest
    COMMAND ${CMAKE_COMMAND}
      -DANTS_AI=$<TARGET_FILE:antsAI>
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsAIUniqueStartsTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/antsAIUniqueStartsTest.cmake)
endif()


###
#  Perform testing
###
set(TestDataSHA512_DIR ${CMAKE_SOURCE_DIR}/TestData)
set(SMALL_DATA_DIR ${TestDataSHA512_DIR}/Data)

ExternalData_expand_arguments(${PROJECT_NAME}FetchData R16_IMAGE DATA{${SMALL_DATA_DIR}/r16slice.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData R64_IMAGE DATA{${SMALL_DATA_DIR}/r64slice.nii.gz})

## antsAI gives the same transform with any number of threads.
if(TARGET antsAI)
  add_test(NAME antsAIThreadsTest
    COMMAND ${CMAKE_COMMAND}
      -DANTS_AI=$<TARGET_FILE:antsAI>
      -DFIXED_IMAGE=${R16_IMAGE}
      -DMOVING_IMAGE=${R64_IMAGE}
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsAIThreadsTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/antsAIThreadsTest.cmake)
endif()

## DenoiseImage with a mask and a shrink factor > 1.
if(TARGET DenoiseImage AND TARGET ThresholdImage AND TARGET MeasureMinMaxMean)
  add_test(NAME DenoiseImageMaskShrinkTest
    COMMAND ${CMAKE_COMMAND}
      -DDENOISE_IMAGE=$<TARGET_FILE:DenoiseImage>
      -DTHRESHOLD_IMAGE=$<TARGET_FILE:ThresholdImage>
      -DMEASURE_MIN_MAX_MEAN=$<TARGET_FILE:MeasureMinMaxMean>
      -DINPUT_IMAGE=${R16_IMAGE}
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/DenoiseImageMaskShrinkTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/DenoiseImageMaskShrinkTest.cmake)
endif()

## antsAI -b aligns an image to itself with the identity, and fails on a blank image.
if(TARGET antsAI AND TARGET antsTransformInfo AND TARGET ImageMath)
  add_test(NAME antsAIBlobAlignmentTest
    COMMAND ${CMAKE_COMMAND}
      -DANTS_AI=$<TARGET_FILE:antsAI>
      -DANTS_TRANSFORM_INFO=$<TARGET_FILE:antsTransformInfo>
      -DIMAGE_MATH=$<TARGET_FILE:ImageMath>
      -DINPUT_IMAGE=${R16_IMAGE}
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsAIBlobAlignmentTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/antsAIBlobAlignmentTest.cmake)
endif()
###
# PSE sub-tests:  Check to see if .txt files and .vtk files also run correctly
###
ExternalData_expand_arguments(${PROJECT_NAME}FetchData DEVIL_IMAGE DATA{${SMALL_DATA_DIR}/Frown.nii})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData ANGEL_IMAGE DATA{${SMALL_DATA_DIR}/Smile.nii})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData DEVIL_IMAGE_TXT DATA{${SMALL_DATA_DIR}/Frown.txt})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData ANGEL_IMAGE_TXT DATA{${SMALL_DATA_DIR}/Smile.txt})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData DEVIL_IMAGE_VTK DATA{${SMALL_DATA_DIR}/Frown.vtk})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData ANGEL_IMAGE_VTK DATA{${SMALL_DATA_DIR}/Smile.vtk})
#ExternalData_expand_arguments(${PROJECT_NAME}FetchData SEG_IMAGE DATA{${SMALL_DATA_DIR}/nslice.nii.gz})

## antsMotionCorr must apply the per-level iterations of -i.
if(TARGET antsMotionCorr AND TARGET StackSlices)
  add_test(NAME antsMotionCorrLevelIterationsTest
    COMMAND ${CMAKE_COMMAND}
      -DANTS_MOTION_CORR=$<TARGET_FILE:antsMotionCorr>
      -DSTACK_SLICES=$<TARGET_FILE:StackSlices>
      -DR16_IMAGE=${R16_IMAGE}
      -DR64_IMAGE=${R64_IMAGE}
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsMotionCorrLevelIterationsTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/antsMotionCorrLevelIterationsTest.cmake)
endif()

## The antsAI rotation search includes the initial rotation.
if(TARGET antsAI AND TARGET antsTransformInfo)
  add_test(NAME antsAIAngleGridTest
    COMMAND ${CMAKE_COMMAND}
      -DANTS_AI=$<TARGET_FILE:antsAI>
      -DANTS_TRANSFORM_INFO=$<TARGET_FILE:antsTransformInfo>
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsAIAngleGridTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/antsAIAngleGridTest.cmake)
endif()

if(RUN_LONG_TESTS)

## A work around for the crazy ANTS command line that is not compatible
## with the testing framework of external tests

ExternalData_expand_arguments(${PROJECT_NAME}FetchData test_mask_VAR DATA{${TestDataSHA512_DIR}/test_mask.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData scale_test_mask_VAR DATA{${TestDataSHA512_DIR}/scale.test_mask.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData rotation_test_mask_VAR DATA{${TestDataSHA512_DIR}/rotation.test_mask.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData translation_test_mask_VAR DATA{${TestDataSHA512_DIR}/translation.test_mask.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData test_image_VAR DATA{${TestDataSHA512_DIR}/test.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData scale_test_image_VAR DATA{${TestDataSHA512_DIR}/scale.test.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData rotation_test_image_VAR DATA{${TestDataSHA512_DIR}/rotation.test.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData rotation_geom_test_image_VAR DATA{${TestDataSHA512_DIR}/rotation.geom.test.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData translation_test_image_VAR DATA{${TestDataSHA512_DIR}/translation.test.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData translation_rescale_test_image_VAR DATA{${TestDataSHA512_DIR}/translation.rescale.test.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData rotation_rescale_test_image_VAR DATA{${TestDataSHA512_DIR}/rotation.rescale.test.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData ANON0006_20_T1_dbg_splayed_image_VAR DATA{${TestDataSHA512_DIR}/ANON0006_20_T1_dbg_splayed.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData ANON0006_20_T1_sag_twisted_image_VAR DATA{${TestDataSHA512_DIR}/ANON0006_20_T1_sag_twisted.nii.gz})

set(antsRegistrationTestName antsRegistrationTest_AffineScaleMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 9
  --compareRadiusTolerance 0
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --random-seed 1
  --convergence 25x20x5 #numberOfIterations 2500
  --shrink-factors 1x1x1
  --smoothing-sigmas 0.1x0.1x0.1
  --metric Mattes[${test_image_VAR},${scale_test_image_VAR},1,200,Regular,0.10] #costMetric & fixedVolume & movingVolume & metricWeight? & numberOfHistogramBins & samplingStrategy? & samplingPercentage(numberOfSamples)
  --transform "Affine[0.001]" #transformType & minimumStepLength
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_${antsRegistrationTestName}.mat}
  --masks [${test_mask_VAR},${scale_test_mask_VAR}] #fixedBinaryVolume & movingBinaryVolume
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz,${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}_inverse.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_AffineScaleNoMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 9
  --compareRadiusTolerance 0
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --convergence 25x20x5
  --shrink-factors 1x1x1
  --smoothing-sigmas 0.1x0.1x0.1
  -u
  --metric Mattes[${test_image_VAR},${scale_test_image_VAR},1,200,Regular,0.10]
  --transform "Affine[0.001]" #transformType & minimumStepLength
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_AffineScaleMasks.mat}
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_AffineRotationMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 25
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --convergence 25x20x5
  --shrink-factors 1x1x1
  --smoothing-sigmas 0.1x0.1x0.1
  --metric Mattes[${test_image_VAR},${rotation_test_image_VAR},1,200,Regular,0.10]
  --transform "Affine[0.001]"
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_${antsRegistrationTestName}.mat}
  --masks [${test_mask_VAR},${rotation_test_mask_VAR}]
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_AffineRotationNoMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 7
  --compareRadiusTolerance 0
  --compareNumberOfPixelsTolerance 777

  antsRegistrationTest
  -v --dimensionality 3
  --convergence 25x20x5
  --shrink-factors 1x1x1
  --smoothing-sigmas 0.1x0.1x0.1
  --metric Mattes[${test_image_VAR},${rotation_test_image_VAR},1,200,Regular,0.10]
  --transform "Affine[0.001]"
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_${antsRegistrationTestName}.mat}
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_AffineTranslationMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 7
  --compareRadiusTolerance 0
  --compareNumberOfPixelsTolerance 777

  antsRegistrationTest
  -v --dimensionality 3
  --convergence 25x20x5
  --shrink-factors 1x1x1
  --smoothing-sigmas 0.1x0.1x0.1
  --metric MeanSquares[${test_image_VAR},${translation_test_image_VAR},1,radius=NA,Regular,0.10]
  --transform "Affine[0.001]"
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_${antsRegistrationTestName}.mat}
  --masks [${test_mask_VAR},${translation_test_mask_VAR}]
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_AffineTranslationNoMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 7
  --compareRadiusTolerance 0
  --compareNumberOfPixelsTolerance 777

  antsRegistrationTest
  -v --dimensionality 3
  --convergence 25x20x5
  --shrink-factors 1x1x1
  --smoothing-sigmas 0.1x0.1x0.1
  --metric MeanSquares[${test_image_VAR},${translation_test_image_VAR},1,radius=NA,Regular,0.10]
  --transform "Affine[0.001]"
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_antsRegistrationTest_AffineTranslationMasks.mat}
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_RigidAnisotropicMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 7
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 1500

  antsRegistrationTest
  -v --dimensionality 3
  --convergence 25x20x5
  --shrink-factors 1x1x1
  --smoothing-sigmas 0.1x0.1x0.1
  --metric Mattes[${ANON0006_20_T1_dbg_splayed_image_VAR},${ANON0006_20_T1_sag_twisted_image_VAR},1,200,Regular,0.20]
  --transform "Rigid[0.001]"
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_antsRegistrationTest_RigidAnisotropicMasks.mat}
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_RigidRotationHeadMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 7
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 777

  antsRegistrationTest
  -v --dimensionality 3
  --convergence 25x20x5
  --shrink-factors 1x1x1
  --smoothing-sigmas 0.1x0.1x0.1
  --metric Mattes[${test_image_VAR},${rotation_test_image_VAR},1,200,Regular,0.20]
  --transform "Rigid[0.001]"
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_${antsRegistrationTestName}.mat}
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_RigidRotationMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 7
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 777

  antsRegistrationTest
  -v --dimensionality 3
  --convergence 25x20x5
  --shrink-factors 1x1x1
  --smoothing-sigmas 0.1x0.1x0.1
  --metric Mattes[${test_image_VAR},${rotation_test_image_VAR},1,200,Regular,0.20]
  --transform "Rigid[0.001]"
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_RigidRotationHeadMasks.mat}
  --masks [${test_mask_VAR},${rotation_test_mask_VAR}]
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_RigidRotationNoMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 7
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 777

  antsRegistrationTest
  -v --dimensionality 3
  --convergence 25x20x5
  --shrink-factors 1x1x1
  --smoothing-sigmas 0.1x0.1x0.1
  --metric Mattes[${test_image_VAR},${rotation_test_image_VAR},1,200,Regular,0.20]
  --transform "Rigid[0.001]"
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_${antsRegistrationTestName}.mat}
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_MSEAffineRotationMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 7
  --compareRadiusTolerance 0
  --compareNumberOfPixelsTolerance 250

  antsRegistrationTest
  -v --dimensionality 3
  --random-seed 1
  --convergence 25x20x5
  --shrink-factors 1x1x1
  --smoothing-sigmas 0.1x0.1x0.1
  --metric MeanSquares[${test_image_VAR},${rotation_test_image_VAR},1,200,Regular,0.10]
  --transform "Affine[0.001]"
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_AffineRotationMasks.mat}
  --masks [${test_mask_VAR},${rotation_test_mask_VAR}]
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_RigidRotGeomNoMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 7
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 777

  antsRegistrationTest
  -v --dimensionality 3
  --metric Mattes[${test_image_VAR},${rotation_geom_test_image_VAR},1,200,Regular,0.10]
  --transform "Rigid[0.05]"
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --metric Mattes[${test_image_VAR},${rotation_geom_test_image_VAR},1,200,Regular,0.10]
  --transform "Rigid[0.005]"
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_${antsRegistrationTestName}.mat}
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_RigidRotaRotaRotNoMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 9
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --metric Mattes[${test_image_VAR},${rotation_test_image_VAR},1,200,Regular,0.10]
  --transform "Rigid[0.05]"
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --metric Mattes[${test_image_VAR},${rotation_test_image_VAR},1,200,Regular,0.10]
  --transform "Rigid[0.001]"
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --metric Mattes[${test_image_VAR},${rotation_test_image_VAR},1,200,Regular,0.10]
  --transform "Rigid[0.00075]"
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_RigidRotationNoMasks.mat}
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_RigidRotaRotaRotNoMasks_Float)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 9
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --float 1
  --metric Mattes[${test_image_VAR},${rotation_test_image_VAR},1,200,Regular,0.10]
  --transform "Rigid[0.05]"
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --metric Mattes[${test_image_VAR},${rotation_test_image_VAR},1,200,Regular,0.10]
  --transform "Rigid[0.001]"
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --metric Mattes[${test_image_VAR},${rotation_test_image_VAR},1,200,Regular,0.10]
  --transform "Rigid[0.00075]"
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_RigidRotationNoMasks_Float.mat}
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_SimilarityRotationMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 11
  --compareRadiusTolerance 0
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --random-seed 1
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --metric Mattes[${test_image_VAR},${rotation_test_image_VAR},1,200,Regular,0.20]
  --transform "Similarity[0.001]"
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_RigidRotationNoMasks.mat}
  --masks [${test_mask_VAR},${rotation_test_mask_VAR}]
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

# set(antsRegistrationTestName antsRegistrationTest_SimilarityRotationNoMasks)
# ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
#   COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
#   --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
#             ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
#   --compareIntensityTolerance 11
#   --compareRadiusTolerance 0
#   --compareNumberOfPixelsTolerance 1000
#
#   antsRegistrationTest
#   -v --dimensionality 3
#   --convergence 25x20x5
#   --shrink-factors 3x2x1
#   --smoothing-sigmas 0x0x0
#   --metric Mattes[${test_image_VAR},${rotation_test_image_VAR},1,200,Regular,0.20]
#   --transform "Similarity[0.001]"
#   --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_${antsRegistrationTestName}.mat}
#   --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
# )

# set(antsRegistrationTestName antsRegistrationTest_SimilarityScaleMasks)
# ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
#   COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
#   --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
#             ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
#   --compareIntensityTolerance 9
#   --compareRadiusTolerance 0
#   --compareNumberOfPixelsTolerance 1200
#
#   antsRegistrationTest
#   -v --dimensionality 3
#   --convergence 25x20x5
#   --shrink-factors 3x2x1
#   --smoothing-sigmas 0x0x0
#   --metric Mattes[${test_image_VAR},${scale_test_image_VAR},1,200,Regular,0.20]
#   --transform "Similarity[0.001]"
#   --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_AffineScaleMasks.mat}
#   --masks [${test_mask_VAR},${scale_test_mask_VAR}]
#   --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
# )

# set(antsRegistrationTestName antsRegistrationTest_SimilarityScaleNoMasks)
# ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
#   COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
#   --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
#             ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
#   --compareIntensityTolerance 9
#   --compareRadiusTolerance 0
#   --compareNumberOfPixelsTolerance 1000
#
#   antsRegistrationTest
#   -v --dimensionality 3
#   --convergence 25x20x5
#   --shrink-factors 3x2x1
#   --smoothing-sigmas 0x0x0
#   --metric Mattes[${test_image_VAR},${scale_test_image_VAR},1,200,Regular,0.20]
#   --transform "Similarity[0.001]"
#   --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_${antsRegistrationTestName}.mat}
#   --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
# )

# set(antsRegistrationTestName antsRegistrationTest_SimilarityTranslationRescaleNoMasks)
# ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
#   COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
#   --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
#             ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
#   --compareIntensityTolerance 7
#   --compareRadiusTolerance 0
#   --compareNumberOfPixelsTolerance 777
#
#   antsRegistrationTest
#   -v --dimensionality 3
#   --convergence 25x20x5
#   --shrink-factors 3x2x1
#   --smoothing-sigmas 0x0x0
#   --metric Mattes[${test_image_VAR},${translation_rescale_test_image_VAR},1,200,Regular,0.20]
#   --transform "Similarity[0.001]"
#   --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_antsRegistrationTest_TranslationRescaleHeadMasks.mat}
#   --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
# )

# set(antsRegistrationTestName antsRegistrationTest_SimilarityTranslationRescaleNoMasks_Float)
# ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
#   COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
#   --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
#             ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
#   --compareIntensityTolerance 7
#   --compareRadiusTolerance 0
#   --compareNumberOfPixelsTolerance 777
#
#   antsRegistrationTest
#   -v --dimensionality 3
#   --float 1
#   --convergence 25x20x5
#   --shrink-factors 3x2x1
#   --smoothing-sigmas 0x0x0
#   --metric Mattes[${test_image_VAR},${translation_rescale_test_image_VAR},1,200,Regular,0.20]
#   --transform "Similarity[0.001]"
#   --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_antsRegistrationTest_TranslationRescaleHeadMasks_Float.mat}
#   --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
# )

set(antsRegistrationTestName antsRegistrationTest_CCSimilarityRotationMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 11
  --compareRadiusTolerance 0
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --metric CC[${test_image_VAR},${rotation_test_image_VAR},1,5]
  --transform "Similarity[0.001]"
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_RigidRotationNoMasks.mat}
  --masks [${test_mask_VAR},${rotation_test_mask_VAR}]
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)


set(antsRegistrationTestName antsRegistrationTest_MSESimilarityRotationMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 11
  --compareRadiusTolerance 0
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --metric MeanSquares[${test_image_VAR},${rotation_test_image_VAR},1,NA]
  --transform "Similarity[0.001]"
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_RigidRotationNoMasks.mat}
  --masks [${test_mask_VAR},${rotation_test_mask_VAR}]
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_MSESimilarityRotationMasks_Float)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 11
  --compareRadiusTolerance 0
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --float 1
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --metric MeanSquares[${test_image_VAR},${rotation_test_image_VAR},1,NA]
  --transform "Similarity[0.001]"
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_RigidRotationNoMasks_Float.mat}
  --masks [${test_mask_VAR},${rotation_test_mask_VAR}]
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_ScaleTranslationRescaleHeadMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 7
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 777

  antsRegistrationTest
  -v --dimensionality 3
  --metric Mattes[${test_image_VAR},${translation_rescale_test_image_VAR},1,200]
  --transform "Rigid[0.001]"
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --metric Mattes[${test_image_VAR},${translation_rescale_test_image_VAR},1,200]
  --transform "Similarity[0.0001]"
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_antsRegistrationTest_TranslationRescaleHeadMasks.mat}
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_ScaleRotationRescaleHeadMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 9
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --metric Mattes[${test_image_VAR},${rotation_rescale_test_image_VAR},1,200]
  --transform "Rigid[0.01]"
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --metric Mattes[${test_image_VAR},${rotation_rescale_test_image_VAR},1,200]
  --transform "Similarity[0.003]"
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_${antsRegistrationTestName}.mat}
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_ScaleRotationRescaleHeadMasks_Float)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 9
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --float 1
  --metric Mattes[${test_image_VAR},${rotation_rescale_test_image_VAR},1,200]
  --transform "Rigid[0.01]"
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --metric Mattes[${test_image_VAR},${rotation_rescale_test_image_VAR},1,200]
  --transform "Similarity[0.003]"
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_${antsRegistrationTestName}.mat}
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_SyNScaleNoMasks)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 9
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --metric Mattes[${test_image_VAR},${scale_test_image_VAR},1,200]
  --transform "SyN[0.25,3.0,0.0]"
  --convergence 100x70x20
  --shrink-factors 3x2x1
  --smoothing-sigmas 2x1x0
  --use-histogram-matching
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_AffineScaleMasks.mat}
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

set(antsRegistrationTestName antsRegistrationTest_SyNScaleNoMasks_Float)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsRegistrationTestName}.result.nii.gz}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 9
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --float 1
  --metric Mattes[${test_image_VAR},${scale_test_image_VAR},1,200]
  --transform "SyN[0.25,3.0,0.0]"
  --convergence 100x70x20
  --shrink-factors 3x2x1
  --smoothing-sigmas 2x1x0
  --use-histogram-matching
  --initial-moving-transform DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_AffineScaleMasks_Float.mat}
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)


## Test initializing stages at each iteration, ensure that only 2 stages result.
## This test is not very robust.  It ensures that the command line options
## can be accepted without failure, but no real testing of results is done.
## The output transform should have 2 levels (1 affine, 1 SyN)
## The next test uses "compareTwoTransforms" to compare the output transform to the baseline.
set(antsRegistrationTestName antsRegistrationTest_initialize_transforms_per_stage )
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  antsRegistrationTest
  -v --dimensionality 3
  --float 0
  --initialize-transforms-per-stage
  --write-composite-transform
  --collapse-output-transforms 0
  --metric Mattes[${test_image_VAR},${scale_test_image_VAR},1,200]
  --transform "Rigid[0.01]"
  --convergence 15
  --shrink-factors 3
  --smoothing-sigmas 2
  --metric Mattes[${test_image_VAR},${scale_test_image_VAR},1,200]
  --transform "Affine[0.001]"
  --convergence 15
  --shrink-factors 3
  --smoothing-sigmas 2
  --metric Mattes[${test_image_VAR},${scale_test_image_VAR},1,200]
  --transform "SyN[0.25,3.0,0.0]"
  --convergence 15
  --shrink-factors 3
  --smoothing-sigmas 2
  --metric Mattes[${test_image_VAR},${scale_test_image_VAR},1,200]
  --transform "SyN[0.25,3.0,0.0]"
  --convergence 11
  --shrink-factors 3
  --smoothing-sigmas 2
  --use-histogram-matching
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)

# Compare the output transform of the antsRegistrationTest_initialize_transforms_per_stage with the baseline file
set(antsRegistrationTestName antsRegistrationTest_initializePerStage_ComparisonTesting)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} compareTwoTransformsTestDriver

  compareTwoTransformsTest
  ${CMAKE_CURRENT_BINARY_DIR}/antsRegistrationTest_initialize_transforms_per_stageComposite.h5
  DATA{${TestDataSHA512_DIR}/antsRegistrationTest_initialize_transforms_per_stageComposite.result.h5}
  )
set_property(TEST ${antsRegistrationTestName} APPEND PROPERTY
  DEPENDS antsRegistrationTest_initialize_transforms_per_stage)

###############
#TEST Development SHOULD BE CONTINUED FROM HERE
###############


### checks that simpleSynRegistration runs without failure ####
set(simpleSynRegistrationTestName simpleSynRegistrationTesting)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${simpleSynRegistrationTestName}
  COMMAND ${LAUNCH_EXE} simpleSynRegistrationTestDriver

  simpleSynRegistrationTest
  ${test_image_VAR}
  ${scale_test_image_VAR}
  DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_AffineScaleMasks.mat}
  ${CMAKE_CURRENT_BINARY_DIR}/${simpleSynRegistrationTestName}
  )

### antsApplyTransforms test #####
set(antsApplyTransformsTestName antsApplyTransformsTesting)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsApplyTransformsTestName}
  COMMAND ${LAUNCH_EXE} antsApplyTransformsTestDriver
  --compare DATA{${TestDataSHA512_DIR}/${antsApplyTransformsTestName}.result.nii.gz}
  ${CMAKE_CURRENT_BINARY_DIR}/${antsApplyTransformsTestName}.test.nii.gz
  --compareIntensityTolerance 9
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 1000

  antsApplyTransformsTest
  -d 3
  -i ${scale_test_image_VAR} #{moving image}
  -r ${test_image_VAR} #{fix image}
  -n linear #{interpolation type}
  -t DATA{${TestDataSHA512_DIR}/${antsApplyTransformsTestName}_InputWarpTransform.nii.gz} #{Warp transform}
  -t DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_AffineScaleMasks.mat} #{Affine Transform}
  -o ${CMAKE_CURRENT_BINARY_DIR}/${antsApplyTransformsTestName}.test.nii.gz #{output file name}
  )

### compare the outputs of the antsRegistration and simpleSynRegistration
# This needs four steps:
# 1- make the output SyN warp transform from antsRegistration
# 2- make the output Syn warp transform from simpleSynRegistration
# 3- apply the produced transforms to antsApplyTransforms
# 4- compare the results of step 3

# we use the results of the previous tests for steps 1 and 2.
# step 3 is done as follows:

set(antsApplyTransformsTestName antsApplyTransformsTestForAntsRegistration)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsApplyTransformsTestName}
  COMMAND ${LAUNCH_EXE} antsApplyTransformsTestDriver

  antsApplyTransformsTest
  -d 3
  -i ${scale_test_image_VAR} #{moving image}
  -r ${test_image_VAR} #{fix image}
  -n linear #{interpolation type}
  -t ${CMAKE_CURRENT_BINARY_DIR}/antsRegistrationTest_SyNScaleNoMasks1Warp.nii.gz #{Warp transform}
  -t DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_AffineScaleMasks.mat} #{Affine Transform}
  -o ${CMAKE_CURRENT_BINARY_DIR}/${antsApplyTransformsTestName}.test.nii.gz #{output file name}
  )
set_property(TEST ${antsApplyTransformsTestName} APPEND PROPERTY DEPENDS antsRegistrationTest_SyNScaleNoMasks)

set(antsApplyTransformsTestName antsApplyTransformsTestForSimpleSynRegistration)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsApplyTransformsTestName}
  COMMAND ${LAUNCH_EXE} antsApplyTransformsTestDriver

  antsApplyTransformsTest
  -d 3
  -i ${scale_test_image_VAR} #{moving image}
  -r ${test_image_VAR} #{fix image}
  -n linear #{interpolation type}
  -t ${CMAKE_CURRENT_BINARY_DIR}/simpleSynRegistrationTestingWarp.nii.gz #{Warp transform}
  -t DATA{${TestDataSHA512_DIR}/Initializer_0.05_antsRegistrationTest_AffineScaleMasks.mat} #{Affine Transform}
  -o ${CMAKE_CURRENT_BINARY_DIR}/${antsApplyTransformsTestName}.test.nii.gz #{output file name}
  )
set_property(TEST ${antsApplyTransformsTestName} APPEND PROPERTY
  DEPENDS simpleSynRegistrationTesting)

# step 4: finally the results are compared together
set(antsApplyTransformsTestName simpleSynRegistration_Vs_antsRegistration)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsApplyTransformsTestName}
  COMMAND ${LAUNCH_EXE} antsApplyTransformsTestDriver
  --compare
  ${CMAKE_CURRENT_BINARY_DIR}/antsApplyTransformsTestForAntsRegistration.test.nii.gz
  ${CMAKE_CURRENT_BINARY_DIR}/antsApplyTransformsTestForSimpleSynRegistration.test.nii.gz
  --compareIntensityTolerance 9
  --compareRadiusTolerance 1
  --compareNumberOfPixelsTolerance 1000

  antsApplyTransformsTest -h
)
set_property(TEST simpleSynRegistration_Vs_antsRegistration APPEND PROPERTY
  DEPENDS antsApplyTransformsTestForSimpleSynRegistration antsApplyTransformsTestForAntsRegistration )
############ End of four step compare tests#################

### checks that CompositeTransformUtil runs without failure using --assemble flag####
# set(CompositeTransformUtilTestName CompositeTransformUtilTest)
# ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${CompositeTransformUtilTestName}
#  COMMAND ${LAUNCH_EXE} CompositeTransformUtilTestDriver

#  CompositeTransformUtilTest
#  --assemble ${CMAKE_CURRENT_BINARY_DIR}/${CompositeTransformUtilTestName}.test.h5
#  DATA{${TestDataSHA512_DIR}/${CompositeTransformUtilTestName}_RigidTransform.mat}
#  DATA{${TestDataSHA512_DIR}/${CompositeTransformUtilTestName}_AffineTransform.mat}
#  DATA{${TestDataSHA512_DIR}/${CompositeTransformUtilTestName}_SyNTransform.nii.gz}
#  )

# Compare the results of the CompositeTransformUtil with the baseline file
#set(CompositeTransformUtilTestName CompositeTransformUtil_ComparisonTesting)
# ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${CompositeTransformUtilTestName}
#  COMMAND ${LAUNCH_EXE} compareTwoTransformsTestDriver

#  compareTwoTransformsTest
#  ${CMAKE_CURRENT_BINARY_DIR}/CompositeTransformUtilTest.test.h5
#  DATA{${TestDataSHA512_DIR}/CompositeTransformUtilTest.result.h5}
#  )
# set_property(TEST ${CompositeTransformUtilTestName} APPEND PROPERTY
#  DEPENDS CompositeTransformUtilTest)

# Tests CompositeTransformUtil when it is run by --disassemble flag
# set(CompositeTransformUtilTestName CompositeTransformUtilTest_disassemble)
# ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${CompositeTransformUtilTestName}
#  COMMAND ${LAUNCH_EXE} CompositeTransformUtilTestDriver
#  --compare
#  DATA{${TestDataSHA512_DIR}/CompositeTransformUtilTest_SyNTransform.nii.gz}
#  ${CMAKE_CURRENT_BINARY_DIR}/02_${CompositeTransformUtilTestName}_DisplacementFieldTransform.nii.gz
#  --compareIntensityTolerance 9
#  --compareRadiusTolerance 1
#  --compareNumberOfPixelsTolerance 1000

#  CompositeTransformUtilTest
#  --disassemble DATA{${TestDataSHA512_DIR}/CompositeTransformUtilTest.result.h5}
#  ${CompositeTransformUtilTestName}
#  )

## Based on conversations with Nick and Brian, it is strange that
## these ToItself functions fail.  It is likely in the ITK scales estimators
## that the problem exists.  It will be addressed later.
if(0) #HACK -- REMOVING THESE TWO FAILING TEST
set(antsRegistrationTestName antsRegistrationTest_CCMetricBrainToItself)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare ${test_image_VAR}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 9
  --compareRadiusTolerance 0
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --metric CC[${test_image_VAR},${test_image_VAR},1,5]
  --transform "Similarity[0.001]"
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)
set(antsRegistrationTestName antsRegistrationTest_MSEMetricBrainToItself)
ExternalData_add_test( ${PROJECT_NAME}FetchData NAME ${antsRegistrationTestName}
  COMMAND ${LAUNCH_EXE} antsRegistrationTestDriver
  --compare ${test_image_VAR}
            ${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz
  --compareIntensityTolerance 9
  --compareRadiusTolerance 0
  --compareNumberOfPixelsTolerance 1000

  antsRegistrationTest
  -v --dimensionality 3
  --convergence 25x20x5
  --shrink-factors 3x2x1
  --smoothing-sigmas 0x0x0
  --metric MeanSquares[${test_image_VAR},${test_image_VAR},1,NA]
  --transform "Similarity[0.001]"
  --output [${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName},${CMAKE_CURRENT_BINARY_DIR}/${antsRegistrationTestName}.test.nii.gz]
)
endif()

############ End of CompositeTransformUtil tests#################

endif()

##############################################################
##############################################################
##############################################################
##############################################################
if(RUN_SHORT_TESTS)
###
#  ANTS metric testing
###

set(AllANTSPrograms
 ANTS
 antsApplyTransforms
 antsApplyTransformsToPoints
 ANTSIntegrateVectorField
 ANTSIntegrateVelocityField
 ANTSJacobian
 antsMotionCorr
 antsRegistration
 antsTransformInfo
 ANTSUseDeformationFieldToGetAffineTransform
 ANTSUseLandmarkImagesToGetAffineTransform
 ANTSUseLandmarkImagesToGetBSplineDisplacementField
 Atropos
 AverageAffineTransform
 AverageImages
 AverageTensorImages
 ClusterImageStatistics
 ComposeMultiTransform
 CompositeTransformUtil
 ConvertImagePixelType
 ConvertScalarImageToRGB
 ConvertToJpg
 CopyImageHeaderInformation
 CreateDisplacementField
 CreateDTICohort
 CreateImage
 CreateWarpedGridImage
 ExtractRegionFromImage
 ExtractRegionFromImageByMask
 ExtractSliceFromImage
 ImageCompare
 ImageMath
 ImageSetStatistics
 KellyKapowski
 KellySlater
 LabelClustersUniquely
 LabelGeometryMeasures
 LabelOverlapMeasures
 LaplacianThickness
 MeasureImageSimilarity
 MeasureMinMaxMean
 MemoryTest
 MultiplyImages
 N3BiasFieldCorrection
 N4BiasFieldCorrection
 PasteImageIntoImage
 PermuteFlipImageOrientationAxes
 PrintHeader
 RebaseTensorImage
 ReorientTensorImage
 ResampleImage
 ResampleImageBySpacing
 ResetDirection
 sccan
 SetDirectionByMatrix
 SetOrigin
 SetSpacing
 SmoothImage
 StackSlices
 SurfaceBasedSmoothing
 SurfaceCurvature
 ThresholdImage
 TileImages
 WarpImageMultiTransform
 WarpTensorImageMultiTransform
 WarpTimeSeriesImageMultiTransform
)

foreach(CurrProg ${AllANTSPrograms})
  set(HELP_FLAG "--help")
  add_test(NAME ${CurrProg}_HELP_LONG  COMMAND ${CurrProg} ${HELP_FLAG} ) ## Just print the help screen
  set(HELP_FLAG "-h" )
  add_test(NAME ${CurrProg}_HELP_SHORT COMMAND ${CurrProg} ${HELP_FLAG} ) ## Just print the help screen
  set_property(TEST ${CurrProg}_HELP_SHORT APPEND PROPERTY DEPENDS ${CurrProg}_HELP_LONG)
endforeach()

## CompositeTransformUtil --assemble with no input transforms must report it, not crash.
add_test(NAME CompositeTransformUtil_ASSEMBLE_NO_INPUTS
  COMMAND CompositeTransformUtil --assemble ${CMAKE_CURRENT_BINARY_DIR}/CompositeTransformUtilNoInputs.h5)
set_tests_properties(CompositeTransformUtil_ASSEMBLE_NO_INPUTS PROPERTIES
  PASS_REGULAR_EXPRESSION "Missing transform names")

## sccan must drop empty arguments before parsing.
add_test(NAME sccan_EMPTY_ARGUMENT COMMAND sccan "" -h "")

## antsMotionCorr: the CSV holds the composed transform of all linear stages.
add_test(NAME antsMotionCorrMultiStageTest
  COMMAND ${CMAKE_COMMAND}
    -DANTS_MOTION_CORR=$<TARGET_FILE:antsMotionCorr>
    -DANTS_APPLY_TRANSFORMS=$<TARGET_FILE:antsApplyTransforms>
    -DIMAGE_MATH=$<TARGET_FILE:ImageMath>
    -DSTACK_SLICES=$<TARGET_FILE:StackSlices>
    -DEXTRACT_SLICE=$<TARGET_FILE:ExtractSliceFromImage>
    -DMEASURE_MIN_MAX_MEAN=$<TARGET_FILE:MeasureMinMaxMean>
    -DFIXED_IMAGE=${R16_IMAGE}
    -DMOVING_IMAGE=${R64_IMAGE}
    -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsMotionCorrMultiStageTest
    -P ${CMAKE_CURRENT_SOURCE_DIR}/antsMotionCorrMultiStageTest.cmake)

###
#  ANTS transform testing
###
# include(ANTS_CC_1_test.cmake)
# include(ANTS_CC_2_test.cmake)
# include(ANTS_CC_3_test.cmake)
# include(ANTS_MSQ_test.cmake)
# include(ANTS_MI_1_test.cmake)
# include(ANTS_MI_2_test.cmake)
# include(ANTS_ELASTIC_test.cmake)
# include(ANTS_GSYN_test.cmake)
# include(ANTS_EXP_test.cmake)
# include(ANTS_SYN_test.cmake)

###
#  ANTS labeled data testing
###
if(RUN_LONG_TESTS)
#   include(ANTS_PSE_MSQ_IMG_test.cmake)

###
#  ANTS images with non-trival rotation header test
###
#ExternalData_expand_arguments(${PROJECT_NAME}FetchData ROT_REF_IMAGE DATA{${SMALL_DATA_DIR}/ref2.nii.gz})
#ExternalData_expand_arguments(${PROJECT_NAME}FetchData ROT_MOV_IMAGE DATA{${SMALL_DATA_DIR}/mov2.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData ROT_REF_IMAGE DATA{${SMALL_DATA_DIR}/r16roth.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData ROT_MOV_IMAGE DATA{${SMALL_DATA_DIR}/r64roth.nii.gz})

  include(ANTS_ROT_GSYN_test.cmake)
  include(ANTS_ROT_EXP_test.cmake)
#add_test(NAME ANTS_ROT_EXP_CLEAN COMMAND rm ${ROT_WARP_FILES})
###
#  Test SyN with time
###
ExternalData_expand_arguments(${PROJECT_NAME}FetchData CHALF_IMAGE DATA{${SMALL_DATA_DIR}/chalf.nii.gz})
ExternalData_expand_arguments(${PROJECT_NAME}FetchData C_IMAGE DATA{${SMALL_DATA_DIR}/c.nii.gz})

include(ANTS_SYN_WITH_TIME_test.cmake)
include(APOC_OTSU_INIT_test.cmake)
endif()

# include(ANTS_PSE_MSQ_TXT_test.cmake)
# include(ANTS_PSE_MSQ_VTK_test.cmake)

endif()

## antsMotionCorr with three stages on the moving files A, B, A (2D+t series made from r16 and r64).
if(TARGET antsMotionCorr AND TARGET ImageMath AND TARGET TileImages)
  add_test(NAME antsMotionCorrStagesTest
    COMMAND ${CMAKE_COMMAND}
      -DANTS_MOTION_CORR=$<TARGET_FILE:antsMotionCorr>
      -DIMAGE_MATH=$<TARGET_FILE:ImageMath>
      -DTILE_IMAGES=$<TARGET_FILE:TileImages>
      -DR16_IMAGE=${R16_IMAGE}
      -DR64_IMAGE=${R64_IMAGE}
      -DTEST_OUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/antsMotionCorrStagesTest
      -P ${CMAKE_CURRENT_SOURCE_DIR}/antsMotionCorrStagesTest.cmake)
endif()

ExternalData_add_target( ${PROJECT_NAME}FetchData )  # Name of data management target
