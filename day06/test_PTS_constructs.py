import unittest

from PTS_constructs_concentration import (
    calculate_construct,
    calculate_dilution,
    parse_fasta_input,
)


class CalculateConstructTests(unittest.TestCase):
    def test_valid_construct_replaces_placeholder_and_returns_results(self):
        result = calculate_construct("AW-[PTS]-C", "Y", 1.0)

        self.assertEqual(result["Full Sequence"], "AWYC")
        self.assertIn("Concentration (µM)", result)
        self.assertIn("MW (Da)", result)

    def test_missing_placeholder_raises_value_error(self):
        with self.assertRaises(ValueError):
            calculate_construct("AWC", "Y", 1.0)

    def test_empty_pts_sequence_raises_value_error(self):
        with self.assertRaises(ValueError):
            calculate_construct("AW-[PTS]-C", "", 1.0)

    def test_lowercase_sequence_with_whitespace_is_cleaned(self):
        result = calculate_construct(" aW \n-[PTS]- c ", " y\nw ", 1.0)

        self.assertEqual(result["Full Sequence"], "AWYWC")
        self.assertIn("MW (Da)", result)

    def test_whitespace_only_pts_sequence_raises_value_error(self):
        with self.assertRaisesRegex(ValueError, "empty"):
            calculate_construct("AW-[PTS]-C", " \n\t ", 1.0)

    def test_invalid_pts_sequence_characters_raise_value_error(self):
        for invalid_character in ("1", "!", "B", "J", "O", "U", "X", "Z"):
            with self.subTest(invalid_character=invalid_character):
                with self.assertRaisesRegex(ValueError, "invalid character"):
                    calculate_construct(
                        "AW-[PTS]-C", f"A{invalid_character}", 1.0
                    )

    def test_numerical_accuracy_pts1(self):
        """Test that the math exactly matches the known values for the PTS1 construct."""
        # The full scaff01 sequence from your dataset
        scaffold = "PKIEEGKLVIWINGDKGYNGLAEVGKKFEKDTGIKVTVEHPDKLEEKFPQVAATGDGPDIIFWAHDRFGGYAQSGLLAEITPDKAFQDKLYPFTWDAVRYNGKLIAYPIAVEALSLIYNKDLLPNPPKTWEEIPALDKELKAKGKSALMFNLQEPYFTWPLIAADGGYAFKYENGKYDIKDVGVDNAGAKAGLTFLVDLIKNKHMNADTDYSIAEAAFNKGETAMTINGPWAWSNIDTSKVNYGVTVLPTFKGQPSKPFVGVLSAGINAASPNKELAKEFLENYLLTDEGLEAVNKDKPLGAVALKSYEEELAKDPRIAATMENAQKGEIMPNIPQMSAFWYAVRTAVINAASGRQTVDEALKDAQTLEVLFQGPCGG-[PTS]-LPQTGGHHHHHH"
        pts_sequence = "TPTPTPTPTPTPTP"
        absorbance = 0.85

        result = calculate_construct(scaffold, pts_sequence, absorbance)

        # Assert that the math exactly matches your known correct outputs
        self.assertEqual(result["Extinction Coefficient"], 66350)
        self.assertEqual(result["MW (Da)"], 44170.54)
        self.assertEqual(result["Concentration (µM)"], 12.81)
        self.assertEqual(result["Concentration (mg/mL)"], 0.57)


class CalculateDilutionTests(unittest.TestCase):
    def test_calculates_stock_and_buffer_volumes(self):
        stock_volume, buffer_volume = calculate_dilution(20.0, 5.0, 100.0)

        self.assertEqual(stock_volume, 25.0)
        self.assertEqual(buffer_volume, 75.0)

    def test_target_equal_to_stock_uses_no_buffer(self):
        stock_volume, buffer_volume = calculate_dilution(5.0, 5.0, 40.0)

        self.assertEqual(stock_volume, 40.0)
        self.assertEqual(buffer_volume, 0.0)

    def test_target_above_stock_raises_value_error(self):
        with self.assertRaisesRegex(ValueError, "cannot exceed"):
            calculate_dilution(5.0, 6.0, 100.0)

    def test_zero_stock_concentration_raises_value_error(self):
        with self.assertRaisesRegex(ValueError, "greater than zero"):
            calculate_dilution(0.0, 0.0, 100.0)

    def test_negative_or_non_finite_values_raise_value_error(self):
        for values in (
            (-1.0, 0.5, 10.0),
            (10.0, -0.5, 10.0),
            (10.0, 0.5, -10.0),
            (float("inf"), 0.5, 10.0),
            (10.0, float("nan"), 10.0),
        ):
            with self.subTest(values=values):
                with self.assertRaises(ValueError):
                    calculate_dilution(*values)


class ParseFastaInputTests(unittest.TestCase):
    def test_parses_multiple_named_sequences_and_normalizes_them(self):
        result = parse_fasta_input(
            ">construct one\n aWy\nc \n>construct two\nP T T\n"
        )

        self.assertEqual(
            result,
            [("construct one", "AWYC"), ("construct two", "PTT")],
        )

    def test_plain_sequence_is_returned_as_one_default_construct(self):
        self.assertEqual(parse_fasta_input(" aWy \nC "), [("PTS1", "AWYC")])

    def test_fasta_sequence_without_header_is_rejected(self):
        with self.assertRaises(ValueError):
            parse_fasta_input("AWYC\n>construct two\nPTT")

    def test_empty_or_invalid_fasta_sequence_is_rejected(self):
        for fasta in (">empty\n", ">invalid\nAX"):
            with self.subTest(fasta=fasta):
                with self.assertRaises(ValueError):
                    parse_fasta_input(fasta)


if __name__ == "__main__":
    unittest.main()
