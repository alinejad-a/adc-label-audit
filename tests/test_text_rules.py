"""The rules that turn trial records into labels. None of these tests touches the network."""
from collections import Counter

import build_labels as bl
from common import alias_index, alias_key, target_mentions

GENES = {
    "NECTIN4": {"aliases": ["NECTIN4", "Nectin-4", "nectin cell adhesion molecule 4"]},
    "ERBB2": {"aliases": ["ERBB2", "HER2", "erb-b2 receptor tyrosine kinase 2"]},
    "MET": {"aliases": ["MET", "c-Met"]},
    "CD19": {"aliases": ["CD19"]},
    "CD22": {"aliases": ["CD22"]},
    "PDCD1": {"aliases": ["PDCD1", "PD-1", "PD1"]},
    "CD28": {"aliases": ["CD28"]},
    "TNFRSF8": {"aliases": ["TNFRSF8", "CD30"]},
}
INDEX = alias_index(GENES, GENES)


def test_alias_key():
    assert alias_key("Nectin-4") == "nectin4"
    assert alias_key("MET") == "MET" and alias_key("met") == "met"   # short names stay case-sensitive
    assert alias_key("12") is None and alias_key("A") is None


def test_a_target_needs_a_targeting_word_beside_it():
    assert target_mentions("an anti-Nectin-4 antibody-drug conjugate", INDEX) == {"NECTIN4"}
    assert target_mentions("a HER2-directed ADC", INDEX) == {"ERBB2"}
    assert target_mentions("targeting c-Met in lung cancer", INDEX) == {"MET"}


def test_a_disease_description_is_not_a_target():
    assert target_mentions("HER2-negative metastatic breast cancer", INDEX) == set()
    assert target_mentions("patients who met the inclusion criteria", INDEX) == set()
    assert target_mentions("HER2-negative breast cancer", INDEX, require_trigger=False) == {"ERBB2"}


def test_adc_names_from_intervention_text():
    assert bl.adc_names("Trastuzumab Deruxtecan (T-DXd)", "deruxtecan") == {"trastuzumab deruxtecan"}
    assert bl.adc_names("brentuximabvedotin 1.8 mg/kg", "vedotin") == {"brentuximab vedotin"}
    assert bl.adc_names("vedotin", "vedotin") == set()
    assert bl.adc_names("Drug: vedotin", "vedotin") == set()         # 'drug' is not an antibody name


def test_misspellings_merge_and_similar_drugs_do_not():
    trials = {"trastuzumab deruxtecan": {1, 2, 3}, "trastuzmab deruxtecan": {4},
              "tisotumab vedotin": {5, 6}, "telisotuzumab vedotin": {7, 8}}
    canon, merged, _ = bl.collapse_spellings(trials)
    assert merged == {"trastuzmab deruxtecan": "trastuzumab deruxtecan"}
    assert canon["trastuzumab deruxtecan"] == {1, 2, 3, 4}
    assert {"tisotumab vedotin", "telisotuzumab vedotin"} <= set(canon)


def test_text_call_is_conservative():
    assert bl.text_call(Counter({"CD276": 5}), 15, {}, 1) == ["CD276"]
    assert bl.text_call(Counter({"PTK7": 1}), 1, {}, 1) == ["PTK7"]          # one trial, one mention
    assert bl.text_call(Counter({"ERBB2": 1}), 4, {}, 1) == []               # too little support
    assert bl.text_call(Counter({"EGFR": 31, "PDCD1": 17}), 51, {}, 1) == [] # runner-up too close
    assert bl.text_call(Counter({"PDCD1": 9, "CD276": 4}), 10, {"PDCD1": 0.4}, 1) == ["CD276"]
    assert bl.text_call(Counter({"PDCD1": 3, "CTLA4": 3}), 5, {}, 2) == ["CTLA4", "PDCD1"]


def test_code_names():
    assert bl.CODE.match("skb264") and bl.CODE.match("ds8201a")
    assert not bl.CODE.match("adcetris") and not bl.CODE.match("tdm1")
    studies = {n: {"interventions": [{"name": "Brentuximab vedotin", "desc": "",
                                      "other": ["SGN-35", "Adcetris", "anti-CD30 ADC"]}]} for n in (1, 2, 3)}
    codes = bl.code_names("brentuximab vedotin", ["SGN35"], {1, 2, 3}, studies, INDEX)
    assert set(codes) == {"sgn35"} and codes["sgn35"] == {"SGN-35", "SGN35"}


def test_code_names_ignore_combination_records():
    studies = {1: {"interventions": [{"name": "Brentuximab vedotin + AB123", "desc": "", "other": ["XY-9000"]}]}}
    assert bl.code_names("brentuximab vedotin", [], {1}, studies, INDEX) == {}


def test_earliest_skips_platform_trials():
    arms = [{"name": str(i), "desc": "", "other": []} for i in range(30)]
    trials = {"NCT1": {"registered": "2009-12-31", "interventions": arms},
              "NCT2": {"registered": "2018-01-09", "interventions": arms[:2]},
              "NCT3": {"registered": "", "interventions": arms[:1]}}
    assert bl.earliest(trials) == ("2018-01-09", "NCT2")
    assert bl.earliest({"NCT1": trials["NCT1"]}) == ("2009-12-31", "NCT1")   # better than no date
    assert bl.earliest({}) == ("", "")


def test_car_targets():
    assert bl.car_targets("CD19 CAR-T cells", INDEX) == {"CD19"}
    assert bl.car_targets("anti-CD19 chimeric antigen receptor T cells", INDEX) == {"CD19"}
    assert bl.car_targets("CD19-directed CAR T", INDEX) == {"CD19"}
    assert bl.car_targets("CD19/CD22 CAR-T", INDEX) == {"CD19", "CD22"}


def test_car_targets_ignore_partners_and_receptor_parts():
    assert bl.car_targets("anti-PD-1 antibody and CAR-T cells", INDEX) == set()
    assert bl.car_targets("a CAR with a CD28 costimulatory domain", INDEX) == set()
    assert bl.car_targets("CD19-positive lymphoma treated with CAR-T", INDEX) == set()


def test_code_names_do_not_borrow_from_the_naked_antibody():
    studies = {n: {"interventions": [{"name": "Trastuzumab", "desc": "", "other": ["HLX02", "RO0452317"]},
                                     {"name": "Trastuzumab deruxtecan", "desc": "", "other": ["DS-8201a"]}]}
               for n in (1, 2, 3)}
    assert set(bl.code_names("trastuzumab deruxtecan", [], {1, 2, 3}, studies, INDEX)) == {"ds8201a"}


def test_adc_targets_read_from_trial_text():
    read = lambda text: bl.adc_targets_in_text(text, INDEX)
    assert read("A Nectin-4 ADC in solid tumours") == {"NECTIN4"}
    assert read("HER2-directed antibody-drug conjugate") == {"ERBB2"}
    assert read("an antibody-drug conjugate targeting c-Met") == {"MET"}
    assert read("an ADC directed to the human HER2 receptor") == {"ERBB2"}
    assert read("anti-HER2 antibody drug conjugates") == {"ERBB2"}


def test_adc_text_rule_ignores_disease_and_partners():
    read = lambda text: bl.adc_targets_in_text(text, INDEX)
    assert read("HER2-positive breast cancer treated with an ADC") == set()
    assert read("an antibody-drug conjugate plus anti-PD-1 antibody") == set()
    assert read("an ADC for HER2-low breast cancer") == set()
    assert read("anti-HER2 antibody") == set()                    # no ADC named at all


def test_adc_text_rule_skips_jargon_and_shared_aliases():
    index = dict(INDEX)
    index["dar"] = {"ADRA1D"}
    index["dm1"] = {"DMPK"}
    index["folatereceptor"] = {"FOLR1", "FOLR2"}
    read = lambda text: bl.adc_targets_in_text(text, index)
    assert read("a DAR 8 antibody drug conjugate") == set()
    assert read("trastuzumab DM1 antibody-drug conjugate") == set()
    assert read("an ADC that targets folate receptor") == set()


def test_blood_cancer_trials_are_recognised():
    import classify_indications as ci
    trial = lambda title, keywords=(): {"title": title, "official": "", "keywords": list(keywords)}
    assert ci.is_blood_trial(trial("CD19 CAR-T in Relapsed B-Cell Lymphoma"))
    assert ci.is_blood_trial(trial("A Study in Patients With R/R AML"))
    assert ci.is_blood_trial(trial("Dose escalation", ["multiple myeloma"]))
    assert not ci.is_blood_trial(trial("A Study in Advanced Solid Tumors"))
    assert not ci.is_blood_trial(trial("HER2-Positive Breast Cancer for All Patients"))
