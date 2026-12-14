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
using MaskImageType = itk::Image<unsigned char, 2>;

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
    (argc > 1) ? fs::path(argv[1]) : (fs::current_path() / "antsRegistrationMixedMasksTest_out");
  fs::create_directories(workDir);

  const std::string f1Path = (workDir / "f1.nii.gz").string();
  const std::string m1Path = (workDir / "m1.nii.gz").string();
  const std::string maskPath = (workDir / "mask.nii.gz").string();
  const std::string halfMaskPath = (workDir / "half_mask.nii.gz").string();

  WriteImageFile(MakeGaussianImage(0.0).GetPointer(), f1Path);
  WriteImageFile(MakeGaussianImage(0.5).GetPointer(), m1Path);
  WriteImageFile(MakeMaskImage(1).GetPointer(), maskPath);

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
  WriteImageFile(halfMask.GetPointer(), halfMaskPath);

  int failures = 0;

  // 1. Mixed [fixed, moving] and single-mask --masks across 3 stages must pass ValidateParameters().
  {
    std::ostringstream sink;
    auto *             prevCout = std::cout.rdbuf(sink.rdbuf());
    const int          rc = ants::antsRegistration({ "-d",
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
    if (rc != EXIT_SUCCESS)
    {
      std::cerr << "FAIL: Mixed single-mask and [fixed, moving] --masks failed across 3 stages\n";
      ++failures;
    }
  }

  // 2. A 2-stage mixed [f, m] + single f must match [f, m] + [f, NULL] (no moving-mask leak into stage 1).
  {
    const std::string  mixedWarped = (workDir / "m2_mixed.nii.gz").string();
    const std::string  explicitWarped = (workDir / "m2_explicit.nii.gz").string();
    std::ostringstream sink;
    auto *             prevCout = std::cout.rdbuf(sink.rdbuf());
    const int          rcMixed = ants::antsRegistration({ "-d",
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
                                             &sink);
    const int          rcExplicit =
      ants::antsRegistration({ "-d",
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
                             &sink);
    std::cout.rdbuf(prevCout);
    if (rcMixed != EXIT_SUCCESS || rcExplicit != EXIT_SUCCESS)
    {
      std::cerr << "FAIL: 2-stage mixed mask registration failed\n";
      ++failures;
    }
    else
    {
      const double diff = MaxAbsDiff(ReadImageFile(mixedWarped), ReadImageFile(explicitWarped));
      if (diff >= 1e-12)
      {
        std::cerr << "FAIL: Stage 0 moving mask leaked into stage 1 (max diff=" << diff << ")\n";
        ++failures;
      }
    }
  }

  // 3. A point-set-only SyN stage with --masks [NULL,movingMask] has no usable virtual domain
  // and must fail cleanly rather than dereferencing a null virtualDomainImage.
  {
    std::ostringstream outSink;
    std::ostringstream errSink;
    auto *             prevCout = std::cout.rdbuf(outSink.rdbuf());
    auto *             prevCerr = std::cerr.rdbuf(errSink.rdbuf());
    const int          rcNullFixed = ants::antsRegistration({ "-d",
                                                              "2",
                                                              "-t",
                                                              "SyN[0.1,3,0]",
                                                              "-m",
                                                              "ICP[" + halfMaskPath + "," + halfMaskPath + ",1]",
                                                              "-c",
                                                              "[1]",
                                                              "-f",
                                                              "1",
                                                              "-s",
                                                              "0",
                                                              "-x",
                                                              "[NULL," + halfMaskPath + "]",
                                                              "-o",
                                                              (workDir / "ps_null_").string() },
                                                   &outSink);
    std::cout.rdbuf(prevCout);
    std::cerr.rdbuf(prevCerr);
    if (rcNullFixed != EXIT_FAILURE)
    {
      std::cerr << "FAIL: Point-set-only SyN stage with [NULL,movingMask] did not return EXIT_FAILURE\n";
      ++failures;
    }
    if (errSink.str().find("no usable virtual domain") == std::string::npos)
    {
      std::cerr << "FAIL: Missing virtual-domain error diagnostic; got: " << errSink.str() << "\n";
      ++failures;
    }
  }

  // 4. A point-set-only SyN stage with a non-null fixed mask ([fixedMask,NULL]) must succeed.
  {
    std::ostringstream sink;
    auto *             prevCout = std::cout.rdbuf(sink.rdbuf());
    const int          rcValidFixed = ants::antsRegistration({ "-d",
                                                               "2",
                                                               "-t",
                                                               "SyN[0.1,3,0]",
                                                               "-m",
                                                               "ICP[" + halfMaskPath + "," + halfMaskPath + ",1]",
                                                               "-c",
                                                               "[1]",
                                                               "-f",
                                                               "1",
                                                               "-s",
                                                               "0",
                                                               "-x",
                                                               "[" + maskPath + ",NULL]",
                                                               "-o",
                                                               (workDir / "ps_valid_").string() },
                                                    &sink);
    std::cout.rdbuf(prevCout);
    if (rcValidFixed != EXIT_SUCCESS)
    {
      std::cerr << "FAIL: Point-set-only SyN stage with [fixedMask,NULL] failed\n";
      ++failures;
    }
  }

  fs::remove_all(workDir);
  return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
