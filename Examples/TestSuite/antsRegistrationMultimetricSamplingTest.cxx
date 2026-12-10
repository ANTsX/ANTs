#include <cmath>
#include <iostream>
#include <sstream>
#include <string>

#include "itkantsRegistrationHelper.h"

#include "itkImageRegionIteratorWithIndex.h"

namespace
{
using ImageType = itk::Image<double, 2>;

ImageType::Pointer
MakeGaussianImage(double shiftX)
{
  auto image = ImageType::New();
  image->SetRegions(ImageType::SizeType{ { 16, 16 } });
  image->Allocate();
  for (itk::ImageRegionIteratorWithIndex<ImageType> it(image, image->GetLargestPossibleRegion()); !it.IsAtEnd(); ++it)
  {
    const double dx = static_cast<double>(it.GetIndex()[0]) - (7.5 + shiftX);
    const double dy = static_cast<double>(it.GetIndex()[1]) - 7.5;
    it.Set(std::exp(-(dx * dx + dy * dy) / 10.0));
  }
  return image;
}
} // namespace

int
main()
{
  using Helper = ants::RegistrationHelper<double, 2>;
  const auto fixed = MakeGaussianImage(0.0);
  const auto moving = MakeGaussianImage(0.5);

  int failures = 0;

  // 1. Conflicting samplingStrategy / samplingPercentage across image metrics in one stage emits a warning.
  {
    auto               helper = Helper::New();
    std::ostringstream log;
    helper->SetLogStream(log);
    helper->AddTranslationTransform(0.1);
    helper->AddMetric(Helper::MeanSquares, fixed, moving, 0, 1.0, Helper::regular, 32, 4, false, 0.5);
    helper->AddMetric(Helper::MeanSquares, fixed, moving, 0, 1.0, Helper::random, 32, 4, false, 0.25);
    helper->SetIterations({ { 1 } });
    helper->SetShrinkFactors({ { 1 } });
    helper->SetSmoothingSigmas({ { 0 } });
    helper->SetSmoothingSigmasAreInPhysicalUnits({ false });
    helper->SetConvergenceWindowSizes({ 10 });
    helper->SetConvergenceThresholds({ 1e-6 });
    const int rc = helper->DoRegistration();
    if (rc != EXIT_SUCCESS)
    {
      std::cerr << "FAIL: Conflicting multi-metric DoRegistration failed\n";
      ++failures;
    }
    if (log.str().find("WARNING: Stage 0 metric 1") == std::string::npos)
    {
      std::cerr << "FAIL: Missing warning for conflicting multi-metric sampling settings\n";
      ++failures;
    }
  }

  // 2. Identical samplingStrategy and samplingPercentage across image metrics emits no warning.
  {
    auto               helper = Helper::New();
    std::ostringstream log;
    helper->SetLogStream(log);
    helper->AddTranslationTransform(0.1);
    helper->AddMetric(Helper::MeanSquares, fixed, moving, 0, 1.0, Helper::regular, 32, 4, false, 0.5);
    helper->AddMetric(Helper::MeanSquares, fixed, moving, 0, 1.0, Helper::regular, 32, 4, false, 0.5);
    helper->SetIterations({ { 1 } });
    helper->SetShrinkFactors({ { 1 } });
    helper->SetSmoothingSigmas({ { 0 } });
    helper->SetSmoothingSigmasAreInPhysicalUnits({ false });
    helper->SetConvergenceWindowSizes({ 10 });
    helper->SetConvergenceThresholds({ 1e-6 });
    const int rc = helper->DoRegistration();
    if (rc != EXIT_SUCCESS)
    {
      std::cerr << "FAIL: Matching multi-metric DoRegistration failed\n";
      ++failures;
    }
    if (log.str().find("WARNING: Stage 0 metric") != std::string::npos)
    {
      std::cerr << "FAIL: Unexpected warning for identical multi-metric sampling settings\n";
      ++failures;
    }
  }

  return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
