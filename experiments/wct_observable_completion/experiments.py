"""Ranking of experiments for the ring levels. Needed yields come from the statistics files; required cross-sections are yields over luminosity."""
import json
import sys

PAPER = {
    "run3": "https://cerncourier.com/a/the-lhc-completes-its-third-run/", "fcc": "https://arxiv.org/pdf/2505.00272", "fcc_time": "https://arxiv.org/pdf/2505.00274", "sus18004": "https://arxiv.org/abs/2111.06296",
    "opendata": "https://cms.cern/news/cms-releases-13-tev-proton-collision-data-2016", "belle": "https://www.kek.jp/en/press/202606051400", "lhcb": "https://home.cern/lhc-delivers-record-number-particle-collisions-2025/",
    "heavy_ion": "https://arxiv.org/abs/1705.07052"}


def rows(stat):
    a = json.load(open(stat + "/asimov.json"))
    b = json.load(open(stat + "/photon_boxes.json"))
    need = lambda lumi, z="5": max(r["pairs_needed_local"][z] for r in a["existence"] if r["lumi"] == lumi and r["E"] in (5., 10.))
    per_year = 1.4e34 * 4 * 1.2e7 / 1e42                              # ab^-1 at 365 GeV: luminosity per point x 4 points x seconds per year
    level = next(r["photons_per_level"]["5"] for r in b["second"] if r["eta"] == .3 and r["B"] == 100.)
    out = [
        dict(rank=1, name="Future e+e- collider at 340-365 GeV, soft photons with missing energy", role="pattern: ratios, equal box widths, line shapes, bands",
             specificity="high: three ratios and common width", free_parameters="E, n, rapidity, yields", background="continuous; neutrino pairs with a photon", data="does not exist", eligible=True,
             needed=dict(second_level_5_sigma=level, ratio_test_4_sigma=300), luminosity_per_year_ab=per_year, cross_section_fb=300 / (5 * per_year * 1000), limits="mass below 180 GeV, so level energies below about 1 to 2 GeV", sources=[PAPER["fcc"], PAPER["fcc_time"]]),
        dict(rank=2, name="CMS and ATLAS Run 3, soft lepton pairs with missing momentum", role="existence and limits; first eligible data", specificity="low: a level ratio needs more than 10^4 pairs",
             free_parameters="E and four yields", background="measured in control regions, about 270 events in 137/fb", data="recorded; spectra not public on 2026-12-31", eligible=True,
             needed=dict(pairs_3_sigma=need(450., "3"), pairs_5_sigma=need(450.)), luminosity_fb=300., cross_section_fb=need(450.) / 450., limits="mass in the hundreds of GeV for level energies of a few GeV", sources=[PAPER["run3"], PAPER["sus18004"]]),
        dict(rank=3, name="High-luminosity LHC, same channel", role="existence", specificity="low", free_parameters="E and four yields", background="as Run 3", data="does not exist", eligible=True,
             needed=dict(pairs_3_sigma=need(3000., "3"), pairs_5_sigma=need(3000.)), luminosity_fb=3000., cross_section_fb=need(3000.) / 3000., limits="as Run 3", sources=[]),
        dict(rank=4, name="Heavy-ion collisions, soft photons or pairs", role="production from many quanta, where the few-particle suppression need not apply", specificity="none yet: no rate, very large soft background", free_parameters="as above, and a thermal rate",
             background="very large", data="exists", eligible=False, needed=None, limits="no quantitative prediction", sources=[PAPER["heavy_ion"]]),
        dict(rank=5, name="LHCb Run 3, prompt soft muon pairs", role="none for a neutral ring that leaves no signal: no missing momentum", specificity="low", free_parameters="as Run 3", background="very large", data="exists", eligible=False, needed=None,
             limits="pair spectrum without a tag", sources=[PAPER["lhcb"]]),
        dict(rank=6, name="Belle II", role="excluded for these rings", specificity="high", free_parameters="as the first", background="continuous", data="exists", eligible=False, needed=None,
             limits="mass below 5.2 GeV would need level energies below about 26 MeV", sources=[PAPER["belle"]]),
        dict(rank=7, name="CMS 2016 open data, soft pairs with missing momentum", role="method development only", specificity="low", free_parameters="as Run 3", background="as Run 3", data="exists; same events as the published 137/fb result whose counts were seen", eligible=False,
             needed=None, limits="not independent", sources=[PAPER["opendata"], PAPER["sus18004"]]),
    ]
    return out


if __name__ == "__main__":
    r = dict(date="2026-12-31", next_eligible="first public Run 3 (13.6 TeV) spectra of soft same-flavour lepton pairs with missing momentum, CMS or ATLAS", rows=rows(sys.argv[1]))
    json.dump(r, open(sys.argv[2], "w"), indent=1)
    for x in r["rows"]:
        print(x["rank"], x["name"], x["needed"], x.get("cross_section_fb"))
