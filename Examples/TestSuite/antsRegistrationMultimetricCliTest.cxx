#include <cmath>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "include/antsRegistration.h"
#include "itkantsRegistrationHelper.h"

#include "itkImageFileReader.h"
#include "itkImageFileWriter.h"
#include "itkImageRegionConstIterator.h"
#include "itkImageRegionIteratorWithIndex.h"

namespace
{
using ImageType = itk::Image<double, 2>;
using MaskImageType = itk::Image<unsigned char, 2>;

ImageType::Pointer
MakeGaussianImage(double spacingVal, double shiftX, double shiftY)
{
  auto image = ImageType::New();
  image->SetRegions(ImageType::SizeType{ { 16, 16 } });
  image->SetSpacing(ImageType::SpacingType{ { spacingVal, spacingVal } });
  image->Allocate();
  for (itk::ImageRegionIteratorWithIndex<ImageType> it(image, image->GetLargestPossibleRegion()); !it.IsAtEnd(); ++it)
  {
    const double dx = static_cast<double>(it.GetIndex()[0]) - (7.5 + shiftX);
    const double dy = static_cast<double>(it.GetIndex()[1]) - (7.5 + shiftY);
    it.Set(std::exp(-(dx * dx + dy * dy) / 10.0));
  }
  return image;
}

MaskImageType::Pointer
MakeMaskImage(unsigned char value)
{
  auto mask = MaskImageType::New();
  mask->SetRegions(MaskImageType::SizeType{ { 16, 16 } });
  mask->Allocate();
  mask->FillBuffer(value);
  return mask;
}

template <typename TImage>
void
WriteImageFile(const TImage * image, const std::string & path)
{
  auto writer = itk::ImageFileWriter<TImage>::New();
  writer->SetFileName(path);
  writer->SetInput(image);
  writer->Update();
}

ImageType::Pointer
ReadImageFile(const std::string & path)
{
  auto reader = itk::ImageFileReader<ImageType>::New();
  reader->SetFileName(path);
  reader->Update();
  return reader->GetOutput();
}

double
MaxAbsDiff(const ImageType * a, const ImageType * b)
{
  double maxDiff = 0.0;
  itk::ImageRegionConstIterator<ImageType> itA(a, a->GetLargestPossibleRegion());
  itk::ImageRegionConstIterator<ImageType> itB(b, b->GetLargestPossibleRegion());
  for (; !itA.IsAtEnd(); ++itA, ++itB)
  {
    maxDiff = std::max(maxDiff, std::abs(itA.Get() - itB.Get()));
  }
  return maxDiff;
}
} // namespace

int
main(int argc, char * argv[])
{
  namespace fs = std::filesystem;
  const fs::path workDir =
    (argc > 1) ? fs::path(argv[1]) : (fs::current_path() / "antsRegistrationMultimetricCliTest_out");
  fs::create_directories(workDir);

  const auto f1 = MakeGaussianImage(1.0, 0.0, 0.0);
  const auto m1 = MakeGaussianImage(1.0, 0.5, 0.0);
  const auto f2 = MakeGaussianImage(10.0, 0.0, 0.0);
  const auto m2 = MakeGaussianImage(10.0, 0.5, 0.0);
  const auto maskOnes = MakeMaskImage(1);

  const std::string f1Path = (workDir / "f1.nii.gz").string();
  const std::string m1Path = (workDir / "m1.nii.gz").string();
  const std::string f2Path = (workDir / "f2.nii.gz").string();
  const std::string m2Path = (workDir / "m2.nii.gz").string();
  const std::string maskPath = (workDir / "mask.nii.gz").string();

  WriteImageFile(f1.GetPointer(), f1Path);
  WriteImageFile(m1.GetPointer(), m1Path);
  WriteImageFile(f2.GetPointer(), f2Path);
  WriteImageFile(m2.GetPointer(), m2Path);
  WriteImageFile(maskOnes.GetPointer(), maskPath);

  int failures = 0;
  const auto expect = [&](bool condition, const char * message) {
    if (!condition)
    {
      std::cerr << "FAIL: " << message << '\n';
      ++failures;
    }
  };

  // 1. --print-similarity-measure-interval must not be clobbered when --write-interval-volumes is omitted.
  {
    std::ostringstream captured;
    auto *             prevCout = std::cout.rdbuf(captured.rdbuf());
    const int          rc = ants::antsRegistration(
      { "-d",
                 "2",
                 "-v",
                 "1",
                 "--print-similarity-measure-interval",
                 "1",
                 "-t",
                 "Translation[0.1]",
                 "-m",
                 "MeanSquares[" + f1Path + "," + m1Path + ",1]",
                 "-c",
                 "[2,1e-6,10]",
                 "-f",
                 "1",
                 "-s",
                 "0",
                 "-o",
                 (workDir / "p1_").string() },
      &captured);
    std::cout.rdbuf(prevCout);
    expect(rc == EXIT_SUCCESS, "Test 1: antsRegistration returned non-zero");
    expect(captured.str().find("FullScaleCCInterval=1") != std::string::npos,
           "Test 1: --print-similarity-measure-interval was clobbered when --write-interval-volumes was omitted");
  }

  // 2. Multi-metric --interpolation Gaussian must use the first metric's fixed image spacing
  //    (metricOption->GetFunction(numberOfMetrics - 1)), not numberOfTransforms - 1.
  {
    const std::string singleWarped = (workDir / "single_gauss.nii.gz").string();
    const std::string multiWarped = (workDir / "multi_gauss.nii.gz").string();
    std::ostringstream sink;
    auto *             prevCout = std::cout.rdbuf(sink.rdbuf());
    const int          rcSingle = ants::antsRegistration(
      { "-d",
                 "2",
                 "-t",
                 "Translation[0.1]",
                 "-m",
                 "MeanSquares[" + f1Path + "," + m1Path + ",1]",
                 "-c",
                 "[0]",
                 "-f",
                 "1",
                 "-s",
                 "0",
                 "--interpolation",
                 "Gaussian",
                 "-o",
                 "[" + (workDir / "g1_").string() + "," + singleWarped + "]" },
      &sink);
    const int rcMulti = ants::antsRegistration(
      { "-d",
                 "2",
                 "-t",
                 "Translation[0.1]",
                 "-m",
                 "MeanSquares[" + f1Path + "," + m1Path + ",1]",
                 "-m",
                 "MeanSquares[" + f2Path + "," + m2Path + ",1]",
                 "-c",
                 "[0]",
                 "-f",
                 "1",
                 "-s",
                 "0",
                 "--interpolation",
                 "Gaussian",
                 "-o",
                 "[" + (workDir / "g2_").string() + "," + multiWarped + "]" },
      &sink);
    std::cout.rdbuf(prevCout);
    expect(rcSingle == EXIT_SUCCESS && rcMulti == EXIT_SUCCESS,
           "Test 2: Gaussian interpolation registration failed");
    const auto imgSingle = ReadImageFile(singleWarped);
    const auto imgMulti = ReadImageFile(multiWarped);
    const double diff = MaxAbsDiff(imgSingle, imgMulti);
    expect(diff < 1e-12,
           "Test 2: Multi-metric Gaussian interpolation used wrong fixed image spacing");
  }

  // 3. Mixed single-mask and [fixed, moving] --masks across 3 stages must keep mask vectors aligned.
  {
    std::ostringstream sink;
    auto *             prevCout = std::cout.rdbuf(sink.rdbuf());
    const int          rc = ants::antsRegistration(
      { "-d",
                 "2",
                 "-t",
                 "Translation[0.1]",
                 "-m",
                 "MeanSquares[" + f1Path + "," + m1Path + ",1]",
                 "-c",
                 "[1]",
                 "-f",
                 "1",
                 "-s",
                 "0",
                 "-x",
                 "[" + maskPath + "," + maskPath + "]",
                 "-t",
                 "Translation[0.1]",
                 "-m",
                 "MeanSquares[" + f1Path + "," + m1Path + ",1]",
                 "-c",
                 "[1]",
                 "-f",
                 "1",
                 "-s",
                 "0",
                 "-x",
                 maskPath,
                 "-t",
                 "Translation[0.1]",
                 "-m",
                 "MeanSquares[" + f1Path + "," + m1Path + ",1]",
                 "-c",
                 "[1]",
                 "-f",
                 "1",
                 "-s",
                 "0",
                 "-x",
                 "[" + maskPath + "," + maskPath + "]",
                 "-o",
                 (workDir / "m3_").string() },
      &sink);
    std::cout.rdbuf(prevCout);
    expect(rc == EXIT_SUCCESS,
           "Test 3: Mixed single-mask and [fixed, moving] --masks failed across 3 stages");

    // Also verify a 2-stage mixed [f, m] + single f does not leak m into stage 1.
    auto halfMask = MakeMaskImage(0);
    for (itk::ImageRegionIteratorWithIndex<MaskImageType> it(halfMask, halfMask->GetLargestPossibleRegion());
         !it.IsAtEnd();
         ++it)
    {
      if (it.GetIndex()[0] < 8)
      {
        it.Set(1);
      }
    }
    const std::string halfMaskPath = (workDir / "half_mask.nii.gz").string();
    WriteImageFile(halfMask.GetPointer(), halfMaskPath);

    const std::string mixedWarped = (workDir / "m2_mixed.nii.gz").string();
    const std::string explicitWarped = (workDir / "m2_explicit.nii.gz").string();
    std::ostringstream sink2;
    auto *             prevCout2 = std::cout.rdbuf(sink2.rdbuf());
    const int          rcMixed = ants::antsRegistration(
      { "-d",
                 "2",
                 "-t",
                 "Translation[0.1]",
                 "-m",
                 "MeanSquares[" + f1Path + "," + m1Path + ",1]",
                 "-c",
                 "[2]",
                 "-f",
                 "1",
                 "-s",
                 "0",
                 "-x",
                 "[" + maskPath + "," + halfMaskPath + "]",
                 "-t",
                 "Translation[0.5]",
                 "-m",
                 "MeanSquares[" + f1Path + "," + m1Path + ",1]",
                 "-c",
                 "[3]",
                 "-f",
                 "1",
                 "-s",
                 "0",
                 "-x",
                 maskPath,
                 "-o",
                 "[" + (workDir / "m2a_").string() + "," + mixedWarped + "]" },
      &sink2);
    const int rcExplicit = ants::antsRegistration(
      { "-d",
                 "2",
                 "-t",
                 "Translation[0.1]",
                 "-m",
                 "MeanSquares[" + f1Path + "," + m1Path + ",1]",
                 "-c",
                 "[2]",
                 "-f",
                 "1",
                 "-s",
                 "0",
                 "-x",
                 "[" + maskPath + "," + halfMaskPath + "]",
                 "-t",
                 "Translation[0.5]",
                 "-m",
                 "MeanSquares[" + f1Path + "," + m1Path + ",1]",
                 "-c",
                 "[3]",
                 "-f",
                 "1",
                 "-s",
                 "0",
                 "-x",
                 "[" + maskPath + ",NULL]",
                 "-o",
                 "[" + (workDir / "m2b_").string() + "," + explicitWarped + "]" },
      &sink2);
    std::cout.rdbuf(prevCout2);
    expect(rcMixed == EXIT_SUCCESS && rcExplicit == EXIT_SUCCESS,
           "Test 3b: 2-stage mixed mask registration failed");
    const auto imgMixed = ReadImageFile(mixedWarped);
    const auto imgExplicit = ReadImageFile(explicitWarped);
    expect(MaxAbsDiff(imgMixed, imgExplicit) < 1e-12,
           "Test 3b: Stage 0 moving mask leaked into stage 1 when stage 1 specified a single mask");
  }

  // 4. Conflicting samplingStrategy / samplingPercentage in a multi-metric stage must emit a warning.
  {
    using Helper = ants::RegistrationHelper<double, 2>;
    auto helper = Helper::New();
    std::ostringstream log;
    helper->SetLogStream(log);
    helper->AddTranslationTransform(0.1);
    helper->AddMetric(Helper::MeanSquares, f1, m1, 0, 1.0, Helper::regular, 32, 4, false, 0.5);
    helper->AddMetric(Helper::MeanSquares, f1, m1, 0, 1.0, Helper::random, 32, 4, false, 0.25);
    helper->SetIterations({ { 1 } });
    helper->SetShrinkFactors({ { 1 } });
    helper->SetSmoothingSigmas({ { 0 } });
    helper->SetSmoothingSigmasAreInPhysicalUnits({ false });
    helper->SetConvergenceWindowSizes({ 10 });
    helper->SetConvergenceThresholds({ 1e-6 });
    const int rc = helper->DoRegistration();
    expect(rc == EXIT_SUCCESS, "Test 4: Multi-metric DoRegistration failed");
    expect(log.str().find("WARNING: Stage 0 metric 1") != std::string::npos,
           "Test 4: Missing warning for conflicting multi-metric sampling settings");
  }

  fs::remove_all(workDir);
  return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
