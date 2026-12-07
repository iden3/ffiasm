const { execSync } = require("child_process");

function sh(command, options) {
    options = options || {};
    console.log(command);
    execSync(command, {cwd: options.cwd, stdio: "inherit"});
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

function downloadGoogleTest() {
    sh("mkdir -p build");
    sh("wget https://github.com/google/googletest/archive/release-1.10.0.tar.gz", {cwd: "build"});
    sh("tar xzf release-1.10.0.tar.gz", {cwd: "build"});
    sh("rm  release-1.10.0.tar.gz", {cwd: "build"});
}

function compileGoogleTest() {
    sh("g++ -Igoogletest -Igoogletest/include -c googletest/src/gtest-all.cc", {cwd: "build/googletest-release-1.10.0"});
    sh("ar -rv libgtest.a gtest-all.o",{cwd: "build/googletest-release-1.10.0"});
}

function createFieldSources() {
    sh("node ../src/buildzqfield.js -q 21888242871839275222246405745257275088696311157297823662689037894645226208583 -n Fq", {cwd: "build"});
    sh("node ../src/buildzqfield.js -q 21888242871839275222246405745257275088548364400416034343698204186575808495617 -n Fr", {cwd: "build"});

    if (process.platform === "darwin") {
        sh("nasm -fmacho64 --prefix _ fq.asm", {cwd: "build"});
    }  else if (process.platform === "linux") {
        sh("nasm -felf64 fq.asm", {cwd: "build"});
    } else throw("Unsupported platform");

    if (process.platform === "darwin") {
        sh("nasm -fmacho64 --prefix _ fr.asm", {cwd: "build"});
    }  else if (process.platform === "linux") {
        sh("nasm -felf64 fr.asm", {cwd: "build"});
    } else throw("Unsupported platform");
}

function createBls12381FieldSources() {
    sh("node ../src/buildzqfield.js -q 4002409555221667393417789825735904156556882819939007885332058136124031650490837864442687629129015664037894272559787 -n Bls12381Fq", {cwd: "build"});
    sh("node ../src/buildzqfield.js -q 52435875175126190479447740508185965837690552500527637822603658699938581184513 -n Bls12381Fr", {cwd: "build"});

    for (const f of ["bls12381fq", "bls12381fr"]) {
        if (process.platform === "darwin") {
            sh(`nasm -fmacho64 --prefix _ ${f}.asm`, {cwd: "build"});
        }  else if (process.platform === "linux") {
            sh(`nasm -felf64 ${f}.asm`, {cwd: "build"});
        } else throw("Unsupported platform");
    }
}

function testSplitParStr() {
    sh("g++" +
        " -Igoogletest-release-1.10.0/googletest/include"+
        " -I."+
        " -I../src"+
        " ../c/splitparstr.cpp"+
        " ../c/splitparstr_test.cpp"+
        " googletest-release-1.10.0/libgtest.a"+
        " -pthread -std=c++11 -o splitparsestr_test", {cwd: "build", nopipe: true}
    );
    sh("./splitparsestr_test", {cwd: "build", nopipe: true});
}

function testAltBn128() {
    sh("g++" +
        " -Igoogletest-release-1.10.0/googletest/include"+
        " -I."+
        " -I../c"+
        " ../c/naf.cpp"+
        " ../c/splitparstr.cpp"+
        " ../c/alt_bn128.cpp"+
        " ../c/alt_bn128_test.cpp"+
        " ../c/misc.cpp"+
        " fq.cpp"+
        " fq.o"+
        " fr.cpp"+
        " fr.o"+
        " googletest-release-1.10.0/libgtest.a"+
        " -o altbn128_test" +
        " -DUSE_ASM -DARCH_X86_64 -DUSE_OPENMP" +
        " -fmax-errors=5 -pthread -std=c++11 -fopenmp -lgmp -g", {cwd: "build", nopipe: true}
    );
    sh("./altbn128_test", {cwd: "build", nopipe: true});
}

function testBls12381() {
    sh("g++" +
        " -Igoogletest-release-1.10.0/googletest/include"+
        " -I."+
        " -I../c"+
        " ../c/naf.cpp"+
        " ../c/splitparstr.cpp"+
        " ../c/bls12_381.cpp"+
        " ../c/bls12_381_test.cpp"+
        " ../c/misc.cpp"+
        " bls12381fq.cpp"+
        " bls12381fq.o"+
        " bls12381fr.cpp"+
        " bls12381fr.o"+
        " googletest-release-1.10.0/libgtest.a"+
        " -o bls12_381_test" +
        " -DUSE_ASM -DARCH_X86_64 -DUSE_OPENMP" +
        " -fmax-errors=5 -pthread -std=c++11 -fopenmp -lgmp -O2", {cwd: "build", nopipe: true}
    );
    sh("./bls12_381_test", {cwd: "build", nopipe: true});
}


function benchMultiExpG1() {
    sh("g++ -O3 -g" +
        " -Igoogletest-release-1.10.0/googletest/include"+
        " -I."+
        " -I../c"+
        " ../c/naf.cpp"+
        " ../c/splitparstr.cpp"+
        " ../c/alt_bn128.cpp"+
        " ../c/misc.cpp"+
        " ../benchmark/multiexp_g1.cpp"+
        " fq.cpp"+
        " fq.o"+
        " fr.cpp"+
        " fr.o"+
        // " googletest-release-1.10.0/libgtest.a"+
        " -o multiexp_g1_benchmark" +
        " -lgmp -pthread -std=c++11 -fopenmp" , {cwd: "build", nopipe: true}
    );
    sh("./multiexp_g1_benchmark 16777216", {cwd: "build", nopipe: true});
}

function benchMultiExpG2() {
    sh("g++" +
        " -Igoogletest-release-1.10.0/googletest/include"+
        " -I."+
        " -I../c"+
        " ../c/naf.cpp"+
        " ../c/splitparstr.cpp"+
        " ../c/alt_bn128.cpp"+
        " ../c/misc.cpp"+
        " ../benchmark/multiexp_g2.cpp"+
        " fq.cpp"+
        " fq.o"+
        " fr.cpp"+
        " fr.o"+
        // " googletest-release-1.10.0/libgtest.a"+
        " -o multiexp_g2_benchmark" +
        " -lgmp -pthread -std=c++11 -fopenmp" , {cwd: "build", nopipe: true}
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
