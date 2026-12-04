#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "include/antsRegistration.h"

#include "itkImageFileReader.h"
#include "itkImageFileWriter.h"
#include "itkImageRegionConstIterator.h"
#include "itkImageRegionIteratorWithIndex.h"

namespace
{
using ImageType = itk::Image<double, 2>;

ImageType::Pointer
MakeGaussianImage(double spacingVal, double shiftX)
{
  auto image = ImageType::New();
  image->SetRegions(ImageType::SizeType{ { 16, 16 } });
  image->SetSpacing(ImageType::SpacingType{ { spacingVal, spacingVal } });
  image->Allocate();
  for (itk::ImageRegionIteratorWithIndex<ImageType> it(image, image->GetLargestPossibleRegion()); !it.IsAtEnd(); ++it)
  {
    const double dx = static_cast<double>(it.GetIndex()[0]) - (7.5 + shiftX);
    const double dy = static_cast<double>(it.GetIndex()[1]) - 7.5;
    it.Set(std::exp(-(dx * dx + dy * dy) / 10.0));
  }
  return image;
}

void
WriteImageFile(const ImageType * image, const std::string & path)
{
  auto writer = itk::ImageFileWriter<ImageType>::New();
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
  double                                   maxDiff = 0.0;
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
    (argc > 1) ? fs::path(argv[1]) : (fs::current_path() / "antsRegistrationMultimetricInterpolatorSpacingTest_out");
  fs::create_directories(workDir);

  const std::string f1Path = (workDir / "f1.nii.gz").string();
  const std::string m1Path = (workDir / "m1.nii.gz").string();
  const std::string f2Path = (workDir / "f2.nii.gz").string();
  const std::string m2Path = (workDir / "m2.nii.gz").string();
  WriteImageFile(MakeGaussianImage(1.0, 0.0).GetPointer(), f1Path);
  WriteImageFile(MakeGaussianImage(1.0, 0.5).GetPointer(), m1Path);
  WriteImageFile(MakeGaussianImage(10.0, 0.0).GetPointer(), f2Path);
  WriteImageFile(MakeGaussianImage(10.0, 0.5).GetPointer(), m2Path);

  const std::string singleWarped = (workDir / "single_gauss.nii.gz").string();
  const std::string multiWarped = (workDir / "multi_gauss.nii.gz").string();

  std::ostringstream sink;
  auto *             prevCout = std::cout.rdbuf(sink.rdbuf());
  const int          rcSingle = ants::antsRegistration({ "-d",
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
  const int          rcMulti = ants::antsRegistration({ "-d",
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

  int failures = 0;
  if (rcSingle != EXIT_SUCCESS || rcMulti != EXIT_SUCCESS)
  {
    std::cerr << "FAIL: Gaussian interpolation registration failed\n";
    ++failures;
  }
  else
  {
    const double diff = MaxAbsDiff(ReadImageFile(singleWarped), ReadImageFile(multiWarped));
    if (diff >= 1e-12)
    {
      std::cerr << "FAIL: Multi-metric Gaussian interpolation used wrong fixed image spacing (max diff=" << diff
                << ")\n";
      ++failures;
    }
  }

  fs::remove_all(workDir);
  return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
