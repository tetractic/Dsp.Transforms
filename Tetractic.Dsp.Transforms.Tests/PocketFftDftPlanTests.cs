// Copyright (C) 2024 Carl Reinke
// SPDX-License-Identifier: BSD-3-Clause

using System.Numerics;
using Xunit;

namespace Tetractic.Dsp.Transforms.Tests;

public static class PocketFftDftPlanTests
{
    [Fact]
    public static void Transform_InterleavedAndComplexEquivalent()
    {
        var plan = new PocketFftDftPlan<double>(2);
        double[] interleavedInput = { 1.0, 2.0, 3.0, 4.0 };
        var complexInput = new Complex<double>[] { new(1.0, 2.0), new(3.0, 4.0) };

        double[] interleavedOutput = new double[4];
        var complexOutput = new Complex<double>[2];

        plan.Transform(interleavedInput, interleavedOutput);
        plan.Transform(complexInput, complexOutput);

        for (int i = 0; i < 2; ++i)
        {
            Assert.Equal(interleavedOutput[2 * i], complexOutput[i].Real, 0);
            Assert.Equal(interleavedOutput[2 * i + 1], complexOutput[i].Imaginary, 0);
        }
    }

    [Fact]
    public static void InverseTransform_InterleavedAndComplexEquivalent()
    {
        var plan = new PocketFftDftPlan<double>(2);
        double[] interleavedInput = { 1.0, 2.0, 3.0, 4.0 };
        var complexInput = new Complex<double>[] { new(1.0, 2.0), new(3.0, 4.0) };

        double[] interleavedOutput = new double[4];
        var complexOutput = new Complex<double>[2];

        plan.InverseTransform(interleavedInput, interleavedOutput);
        plan.InverseTransform(complexInput, complexOutput);

        for (int i = 0; i < 2; ++i)
        {
            Assert.Equal(interleavedOutput[2 * i], complexOutput[i].Real, 0);
            Assert.Equal(interleavedOutput[2 * i + 1], complexOutput[i].Imaginary, 0);
        }
    }

    [Fact]
    public static void InverseTransformUnnormalized_InterleavedAndComplexEquivalent()
    {
        var plan = new PocketFftDftPlan<double>(2);
        double[] interleavedInput = { 1.0, 2.0, 3.0, 4.0 };
        var complexInput = new Complex<double>[] { new(1.0, 2.0), new(3.0, 4.0) };

        double[] interleavedOutput = new double[4];
        var complexOutput = new Complex<double>[2];

        plan.InverseTransformUnnormalized(interleavedInput, interleavedOutput);
        plan.InverseTransformUnnormalized(complexInput, complexOutput);

        for (int i = 0; i < 2; ++i)
        {
            Assert.Equal(interleavedOutput[2 * i], complexOutput[i].Real, 0);
            Assert.Equal(interleavedOutput[2 * i + 1], complexOutput[i].Imaginary, 0);
        }
    }
}
