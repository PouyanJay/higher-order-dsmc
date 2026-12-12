#!/bin/sh
# Makes the results of this folder again: the tests that are run ahead of
# time, each with the command line runner, one file for each.
#
#   sh results/make.sh            every result
#   sh results/make.sh 5 10       those of Tests 5 and 10
#
# The same commands give the same files on every machine: a run is known
# by its seed alone. Test 15 is the one exception: its numbers are times,
# and belong to the machine and the moment. Run it on a machine that does
# nothing else. They take about nine hours together on a laptop of
# ten processors: three hours without Tests 9 and 11 (of which Test 13
# is an hour and Test 12 forty minutes for its two files), an hour for
# Test 9 and five for Test 11.
set -eu
cd "$(dirname "$0")/.."
cargo build --release -p hdsmc-tests
run=target/release/hdsmc-tests
asked=" ${*:-4 5 6 7 8 9 10 11 12 13 15} "

wanted() {
    case "$asked" in *" $1 "*) return 0 ;; *) return 1 ;; esac
}

# The tail of Test 4: the fast particles that one step adds, in as many
# runs as it takes to see the error of the method above its scatter.
if wanted 4; then
    $run 4 --methods nanbu --steps 0.5 --runs 600 --out results/test-4-tail-nanbu-0.5.json
    $run 4 --methods nanbu --steps 0.3 --runs 4000 --out results/test-4-tail-nanbu-0.3.json
    $run 4 --methods nanbu --steps 0.1 --runs 100000 --out results/test-4-tail-nanbu-0.1.json
    $run 4 --methods hdsmc-2 --steps 0.5 --runs 40000 --out results/test-4-tail-hdsmc-2-0.5.json
fi

# The beam through a slab, with more runs and particles than a page has
# time for, and at the three steps.
if wanted 8; then
    $run 8 --runs 64 --particles 20000 --steps 0.1,0.3,0.5 --out results/test-8.json
fi

# With hard spheres a step of the same collision fraction is 3.7 times
# shorter than with Maxwell molecules: a step of 0.1 is 0.027 mean
# collision times. So the methods are run at 0.3 and 0.5, and 0.1 is the
# very short step.
spheres="--gas hard-spheres --steps 0.3,0.5 --short-step 0.1"

# The wall set in motion.
if wanted 10; then
    $run 10 --out results/test-10-maxwell-molecules.json
    $run 10 $spheres --out results/test-10-hard-spheres.json
fi

# The viscosity.
if wanted 5; then
    $run 5 --out results/test-5-maxwell-molecules.json
    $run 5 $spheres --time 3000 --out results/test-5-hard-spheres.json
fi

# The heat conduction and the Prandtl number.
if wanted 6; then
    $run 6 --out results/test-6-maxwell-molecules.json
    $run 6 $spheres --particles 200000 --out results/test-6-hard-spheres.json
fi

# The torque between two cylinders: Kuhlthau's cylinders with the wider
# gap, at four speeds of the inner one.
if wanted 9; then
    $run 9 --out results/test-9.json
fi

# The vortices between the same cylinders, in a gas twice as dense.
if wanted 11; then
    $run 11 --out results/test-11.json
fi

# The drift of argon through helium, with more runs and particles than
# a page has time for.
if wanted 7; then
    $run 7 --runs 96 --particles 200000 --out results/test-7.json
fi

# A mixture of argon and helium spun up in a cylinder.
# And the same at the speed of the article's wall, 3.635 thermal speeds,
# in a cylinder small enough for its shells to be thinner than the layer
# of argon at the wall: the separation of a fast rotation.
if wanted 12; then
    $run 12 --out results/test-12.json
    $run 12 --wall-speed 3.635 --radii "[0,20]" --cells 160 --time 160 --runs 8 \
        --out results/test-12-fast.json
fi

# Argon and helium left to mix along a tube.
if wanted 13; then
    $run 13 --out results/test-13.json
fi

# The same collisions, side by side: the time of a step on more and
# more processors, in one cell of 4 million particles at the three steps,
# and at the step 0.3 in a smaller cell and in a larger one. Four minutes.
if wanted 15; then
    $run 15 --processors 1,2,3,4,6,8,10 --steps 0.1,0.3,0.5 --runs 5 --out results/test-15.json
    $run 15 --particles 400000 --runs 5 --out results/test-15-small-cell.json
    $run 15 --particles 10000000 --out results/test-15-large-cell.json
fi
