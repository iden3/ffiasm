const fieldTests = require("./tester/fieldtests.js");

const bigInt = require("big-integer");

fieldTests(new bigInt("52435875175126190479447740508185965837690552500527637822603658699938581184513"), "bls12_381r");
