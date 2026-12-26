const { execSync } = require("child_process");

function sh(command, options) {
    options = options || {};
    console.log(command);
    execSync(command, {cwd: options.cwd, stdio: "inherit"});
}

// nasm options for the x86-64 asm, or null on other architectures, which do not use it.
function nasmFormat() {
    if (process.arch !== "x64") return null;
    if (process.platform === "darwin") return "-fmacho64 --prefix _";
    if (process.platform === "linux") return "-felf64";
    throw("Unsupported platform");
}

// The generated sources of the given fields, with the asm for this architecture, and the
// defines that select it, as test/tester/buildzqfieldtester.js picks them.
function fieldSources(names) {
    if (process.arch === "x64") {
        return " -DUSE_ASM -DARCH_X86_64" + names.map((f) => ` ${f}.cpp ${f}.o`).join("");
    } else if (process.arch === "arm64") {
        // <field>_raw_generic.cpp has C++ linkage, so it does not clash with the asm: it supplies
        // the raw functions that fr.hpp declares without extern "C" on arm64.
        return " -DUSE_ASM -DARCH_ARM64" +
            names.map((f) => ` ${f}.cpp ${f}_generic.cpp ${f}_raw_generic.cpp ${f}_raw_arm64.s`).join("");
    }
    throw("Unsupported architecture");
}

// OpenMP and GMP flags. c/ includes <omp.h> only with USE_OPENMP. Apple clang has no OpenMP
// runtime of its own and takes Homebrew's libomp, and Homebrew on Apple Silicon installs out of
// the default search paths.
function platformFlags() {
    if (process.platform === "darwin") {
        const brew = execSync("brew --prefix").toString().trim();
        return ` -I${brew}/include -L${brew}/lib` +
            ` -I${brew}/opt/libomp/include -L${brew}/opt/libomp/lib -DUSE_OPENMP -Xpreprocessor -fopenmp -lomp`;
    }
    return " -DUSE_OPENMP -fopenmp";
}

function cli(tasks) {
    const name = process.argv[2];
    if (!tasks[name]) {
        console.log("Usage: npm run task <task>");
        console.log("Tasks: " + Object.keys(tasks).join(", "));
        process.exit(1);
    }
    tasks[name](...process.argv.slice(3));
}

function cleanAll() {
    sh("rm -rf build");
}

// The last googletest release that supports C++11. 1.10.0 does not build with current compilers.
const GTEST_VERSION = "1.12.1";
const GTEST = `googletest-release-${GTEST_VERSION}`;

function downloadGoogleTest() {
    sh("mkdir -p build");
    sh(`curl -sSfL -o ${GTEST}.tar.gz https://github.com/google/googletest/archive/refs/tags/release-${GTEST_VERSION}.tar.gz`, {cwd: "build"});
    sh(`tar xzf ${GTEST}.tar.gz`, {cwd: "build"});
    sh(`rm ${GTEST}.tar.gz`, {cwd: "build"});
}

function compileGoogleTest() {
    sh("g++ -Igoogletest -Igoogletest/include -c googletest/src/gtest-all.cc", {cwd: `build/${GTEST}`});
    sh("ar -rv libgtest.a gtest-all.o",{cwd: `build/${GTEST}`});
}

function createFieldSources() {
    sh("node ../src/buildzqfield.js -q 21888242871839275222246405745257275088696311157297823662689037894645226208583 -n Fq", {cwd: "build"});
    sh("node ../src/buildzqfield.js -q 21888242871839275222246405745257275088548364400416034343698204186575808495617 -n Fr", {cwd: "build"});

    const format = nasmFormat();
    if (format) {
        for (const f of ["fq", "fr"]) sh(`nasm ${format} ${f}.asm`, {cwd: "build"});
    }
}

function createBls12381FieldSources() {
    sh("node ../src/buildzqfield.js -q 4002409555221667393417789825735904156556882819939007885332058136124031650490837864442687629129015664037894272559787 -n Bls12381Fq", {cwd: "build"});
    sh("node ../src/buildzqfield.js -q 52435875175126190479447740508185965837690552500527637822603658699938581184513 -n Bls12381Fr", {cwd: "build"});

    const format = nasmFormat();
    if (format) {
        for (const f of ["bls12381fq", "bls12381fr"]) sh(`nasm ${format} ${f}.asm`, {cwd: "build"});
    }
}

function testSplitParStr() {
    sh("g++" +
        ` -I${GTEST}/googletest/include`+
        " -I."+
        " -I../src"+
        " ../c/splitparstr.cpp"+
        " ../c/splitparstr_test.cpp"+
        ` ${GTEST}/libgtest.a`+
        " -pthread -std=c++11 -o splitparsestr_test", {cwd: "build", nopipe: true}
    );
    sh("./splitparsestr_test", {cwd: "build", nopipe: true});
}

function testAltBn128() {
    sh("g++" +
        ` -I${GTEST}/googletest/include`+
        " -I."+
        " -I../c"+
        " ../c/naf.cpp"+
        " ../c/splitparstr.cpp"+
        " ../c/alt_bn128.cpp"+
        " ../c/alt_bn128_test.cpp"+
        " ../c/misc.cpp"+
        fieldSources(["fq", "fr"])+
        ` ${GTEST}/libgtest.a`+
        " -o altbn128_test" +
        platformFlags() +
        " -fmax-errors=5 -pthread -std=c++11 -lgmp -g", {cwd: "build", nopipe: true}
    );
    sh("./altbn128_test", {cwd: "build", nopipe: true});
}

function testBls12381() {
    sh("g++" +
        ` -I${GTEST}/googletest/include`+
        " -I."+
        " -I../c"+
        " ../c/naf.cpp"+
        " ../c/splitparstr.cpp"+
        " ../c/bls12_381.cpp"+
        " ../c/bls12_381_test.cpp"+
        " ../c/misc.cpp"+
        fieldSources(["bls12381fq", "bls12381fr"])+
        ` ${GTEST}/libgtest.a`+
        " -o bls12_381_test" +
        platformFlags() +
        " -fmax-errors=5 -pthread -std=c++11 -lgmp -O2", {cwd: "build", nopipe: true}
    );
    sh("./bls12_381_test", {cwd: "build", nopipe: true});
}


function benchMultiExpG1() {
    sh("g++ -O3 -g" +
        ` -I${GTEST}/googletest/include`+
        " -I."+
        " -I../c"+
        " ../c/naf.cpp"+
        " ../c/splitparstr.cpp"+
        " ../c/alt_bn128.cpp"+
        " ../c/misc.cpp"+
        " ../benchmark/multiexp_g1.cpp"+
        fieldSources(["fq", "fr"])+
        " -o multiexp_g1_benchmark" +
        platformFlags() +
        " -lgmp -pthread -std=c++11" , {cwd: "build", nopipe: true}
    );
    sh("./multiexp_g1_benchmark 16777216", {cwd: "build", nopipe: true});
}

function benchMultiExpG2() {
    sh("g++" +
        ` -I${GTEST}/googletest/include`+
        " -I."+
        " -I../c"+
        " ../c/naf.cpp"+
        " ../c/splitparstr.cpp"+
        " ../c/alt_bn128.cpp"+
        " ../c/misc.cpp"+
        " ../benchmark/multiexp_g2.cpp"+
        fieldSources(["fq", "fr"])+
        " -o multiexp_g2_benchmark" +
        platformFlags() +
        " -lgmp -pthread -std=c++11" , {cwd: "build", nopipe: true}
    );
    sh("./multiexp_g2_benchmark 16777216", {cwd: "build", nopipe: true});
}

cli({
    cleanAll,
    downloadGoogleTest,
    compileGoogleTest,
    createFieldSources,
    createBls12381FieldSources,
    testSplitParStr,
    testAltBn128,
    testBls12381,
    benchMultiExpG1,
    benchMultiExpG2,
});
