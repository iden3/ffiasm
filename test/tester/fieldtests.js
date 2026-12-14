const tester = require("./buildzqfieldtester.js");

const { ZqField, Scalar } = require("ffjavascript");

module.exports = fieldTests;

// Declares the tests of a field. Each field has its own spec file so that mocha can run them in parallel.
function fieldTests(curve, name) {
    describe("field asm test " + name, function () {
        this.timeout(1000000000);
        for (const mode of ["asm", "generic"]) {
            generateTest(curve, name, mode);
        }
    });
}

function generateTest(curve, name, mode) {
    name = name + " " + mode;
    it(name + " add", async () => {
        const tv = buildTestVector2(curve, "add");
        await tester(curve, tv, mode);
    });
    it(name + " sub", async () => {
        const tv = buildTestVector2(curve, "sub");
        await tester(curve, tv, mode);
    });
    it(name + " neg", async () => {
        const tv = buildTestVector1(curve, "neg");
        await tester(curve, tv, mode);
    });
    it(name + " square", async () => {
        const tv = buildTestVector1(curve,"square");
        await tester(curve, tv, mode);
    });
    it(name + " mul", async () => {
        const tv = buildTestVector2(curve, "mul");
        await tester(curve, tv, mode);
    });
    it(name + " eq", async () => {
        const tv = buildTestVector2(curve, "eq");
        await tester(curve, tv, mode);
    });
    it(name + " neq", async () => {
        const tv = buildTestVector2(curve, "neq");
        await tester(curve, tv, mode);
    });
    it(name + " lt", async () => {
        const tv = buildTestVector2(curve, "lt");
        await tester(curve, tv, mode);
    });
    it(name + " gt", async () => {
        const tv = buildTestVector2(curve, "gt");
        await tester(curve, tv, mode);
    });
    it(name + " leq", async () => {
        const tv = buildTestVector2(curve, "leq");
        await tester(curve, tv, mode);
    });
    it(name + " geq", async () => {
        const tv = buildTestVector2(curve, "geq");
        await tester(curve, tv, mode);
    });
    it(name + " logical and", async () => {
        const tv = buildTestVector2(curve,"land");
        await tester(curve, tv, mode);
    });
    it(name + " logical or", async () => {
        const tv = buildTestVector2(curve, "lor");
        await tester(curve, tv, mode);
    });
    it(name + " logical not", async () => {
        const tv = buildTestVector1(curve,"lnot");
        await tester(curve, tv, mode);
    });
    it(name + " idiv", async () => {
        const tv = buildTestVector2(curve,"idiv");
        await tester(curve, tv, mode);
    });
    it(name + " inv", async () => {
        const tv = buildTestVector1(curve, "inv");
        await tester(curve, tv, mode);
    });
    it(name + " div", async () => {
        const tv = buildTestVector2(curve, "div");
        await tester(curve, tv, mode);
    });
    it(name + " shl", async () => {
        const tv = buildTestVector2(curve, "shl");
        await tester(curve, tv, mode);
    });
    it(name + " shr", async () => {
        const tv = buildTestVector2(curve, "shr");
        await tester(curve, tv, mode);
    });
    it(name + " band", async () => {
        const tv = buildTestVector2(curve, "band");
        await tester(curve, tv, mode);
    });
    it(name + " bor", async () => {
        const tv = buildTestVector2(curve, "bor");
        await tester(curve, tv, mode);
    });
    it(name + " bxor", async () => {
        const tv = buildTestVector2(curve, "bxor");
        await tester(curve, tv, mode);
    });
    it(name + " bnot", async () => {
        const tv = buildTestVector1(curve, "bnot");
        await tester(curve, tv, mode);
    });

}

function buildTestVector2(p, op) {
    const F = new ZqField(p);
    const tv = [];
    const nums = getCriticalNumbers(p, 2);

    const excludeZero = ["div", "mod", "idiv"].indexOf(op) >= 0;

    for (let i=0; i<nums.length; i++) {
        for (let j=0; j<nums.length; j++) {
            if ((excludeZero)&&(nums[j][0] == 0n)) continue;
            tv.push([
                [nums[i][1], nums[j][1], op],
                toElement(F[op](nums[i][0], nums[j][0]))
            ]);
        }
    }

    return tv;
}

function buildTestVector1(p, op) {
    const F = new ZqField(p);
    const tv = [];
    const nums = getCriticalNumbers(p, 2);

    const excludeZero = ["inv"].indexOf(op) >= 0;

    for (let i=0; i<nums.length; i++) {
        if ((excludeZero)&&(nums[i][0] == 0n)) continue;
        tv.push([
            [nums[i][1], op],
            toElement(F[op](nums[i][0]))
        ]);
    }

    return tv;
}

// The comparisons of ZqField return a boolean. The generated code returns the element 1 or 0.
function toElement(v) {
    if (typeof v == "boolean") return v ? 1n : 0n;
    return BigInt(v);
}

function getCriticalNumbers(p, lim) {
    const numbers = [];
    const bitLength = Scalar.bitLength(p);

    addFrontier(0n);
    addFrontier(32n);
    addFrontier(64n);
    addFrontier(BigInt(bitLength));
    addFrontier(1n << 31n);
    addFrontier(p - (1n << 31n));
    addFrontier(1n << 32n);
    addFrontier(p - (1n << 32n));
    addFrontier(1n << 63n);
    addFrontier(p - (1n << 63n));
    addFrontier(1n << 64n);
    addFrontier(p - (1n << 64n));
    addFrontier(1n << BigInt(bitLength-1));
    addFrontier(p >> 1n);

    function addFrontier(f) {
        for (let i=-lim; i<=lim; i++) {
            let n = f + BigInt(i);
            n = n % p;
            if (n < 0n) n = p + n;
            addNumber(n);
        }
    }

    return numbers;

    function addNumber(n) {
        if (n < 0x80000000n) {
            addShortPositive(n);
            addShortMontgomeryPositive(n);
        }
        if (n >= p - 0x80000000n) {
            addShortNegative(n);
            addShortMontgomeryNegative(n);
        }
        addLongNormal(n);
        addLongMontgomery(n);

        function addShortPositive(a) {
            numbers.push([a, "0x"+a.toString(16)]);
        }

        function addShortMontgomeryPositive(a) {
            let S = "0x" + ((0x40n << 56n) + a).toString(16);
            S = S + "," + getLongString(toMontgomery(a));
            numbers.push([a, S]);
        }

        function addShortNegative(a) {
            const b = 0x80000000n + (a - (p - 0x80000000n));
            numbers.push([a, "0x"+b.toString(16)]);
        }

        function addShortMontgomeryNegative(a) {
            const b = 0x80000000n + (a - (p - 0x80000000n));
            let S = "0x" + ((0x40n << 56n) + b).toString(16);
            S = S + "," + getLongString(toMontgomery(a));
            numbers.push([a, S]);
        }

        function addLongNormal(a) {
            let S = "0x" + (0x80n << 56n).toString(16);
            S = S + "," + getLongString(a);
            numbers.push([a, S]);
        }


        function addLongMontgomery(a) {

            let S = "0x" + (0xC0n << 56n).toString(16);
            S = S + "," + getLongString(toMontgomery(a));
            numbers.push([a, S]);
        }

        function getLongString(a) {
            if (a == 0n) {
                return "0x0";
            }
            let r = a;
            let S = "";
            while (r != 0n) {
                if (S!= "") S = S+",";
                S += "0x" + (r & 0xFFFFFFFFFFFFFFFFn).toString(16);
                r = r >> 64n;
            }
            return S;
        }

        function toMontgomery(a) {
            const n64 = Math.floor((bitLength - 1) / 64)+1;
            const R = 1n << BigInt(n64*64);
            return (a * R) % p;
        }

    }
}
