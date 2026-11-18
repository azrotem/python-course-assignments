import unittest

from PTS_constructs_concentration import calculate_construct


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


if __name__ == "__main__":
    unittest.main()
