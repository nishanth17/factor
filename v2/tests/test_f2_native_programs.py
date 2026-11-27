"""Integer and liveness proofs for F2's feature-specific native programs."""

import unittest
from dataclasses import replace

from v2.ecm import curve_exact_chains as chains
from v2.ecm import curve_native_programs as programs
from v2.ecm.curve_chain_data import ROWS
from v2.tests.resource_stops import InterruptBudget


class NativeProgramTests(unittest.TestCase):
    def test_exact_operation_traces_and_slot_reuse(self):
        budget = InterruptBudget(seconds=3, cpu_seconds=3)
        for scalar in range(1, 128):
            for chain in (
                chains.binary(scalar),
                chains.window(scalar),
                chains.double_base(scalar, budget),
            ):
                expected = []
                chains.execute(
                    chain,
                    1,
                    lambda a, b: expected.append(a + b) or a + b,
                    lambda a: expected.append(2 * a) or 2 * a,
                    lambda a: expected.append(3 * a) or 3 * a,
                    lambda a: -a,
                    budget,
                )
                for model in ("edwards", "hessian"):
                    for native_tripling in (False, True):
                        compiled = programs.compile_full(
                            chain, model=model, native_tripling=native_tripling
                        )
                        self.assertEqual(
                            programs.scalar_trace(compiled), tuple(expected)
                        )
                        self.assertLessEqual(compiled.slots, 16)

    def test_entire_published_catalogue_has_exact_register_proofs(self):
        for scalar, actions, output in ROWS:
            chain = chains.FullChain(scalar, actions, output)
            compiled = programs.compile_full(chain)
            self.assertTrue(programs.verify_program(compiled))
            self.assertLessEqual(compiled.slots, 8)

    def test_tampering_scalar_registers_and_coordinate_dependencies(self):
        original = programs.compile_full(chains.binary(31))
        with self.assertRaises(ValueError):
            programs.verify_program(replace(original, scalar=32))
        damaged = bytearray(original.code)
        damaged[0:2] = b"\xff\xff"
        with self.assertRaises(ValueError):
            programs.verify_program(replace(original, code=bytes(damaged)))
        damaged = bytearray(original.code)
        damaged[-1] = 0
        with self.assertRaises(ValueError):
            programs.verify_program(replace(original, code=bytes(damaged)))

    def test_identity_binds_model_and_tripling(self):
        chain = chains.binary(31)
        edwards = programs.compile_full(chain)
        hessian = programs.compile_full(chain, model="hessian")
        composed = programs.compile_full(chain, native_tripling=False)
        self.assertNotEqual(edwards.identity, hessian.identity)
        self.assertNotEqual(edwards.identity, composed.identity)
        self.assertEqual(
            edwards.identity, programs.compile_full(chain).identity
        )


if __name__ == "__main__":
    unittest.main()
