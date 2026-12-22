
import re, unicodedata
def strip(s): return unicodedata.normalize("NFKD", s or "").encode("ascii","ignore").decode()

AMZ_CC = {"BR","PE","CO","EC","BO","VE"}
WHOLE = {"GF","SR","GY"}
# Amazonian patterns per country (on accent-stripped text; case-sensitive where words are common)
P = {
 "BR": [r"\bManaus\b", r"\bBelem\b", r"\bPorto Velho\b", r"\bRio Branco\b", r"\bMacapa\b", r"\bBoa Vista\b",
        r"\bSantarem\b", r"\bAnanindeua\b", r"\bMaraba\b", r"\bAltamira\b", r"\bTefe\b", r"\bParintins\b",
        r"\bCruzeiro do Sul\b", r"\bJi-?Parana\b", r"\bPalmas\b", r"\bAraguaina\b", r"\bGurupi\b", r"\bCuiaba\b",
        r"\bSinop\b", r"\bRondonopolis\b", r"\bCaceres\b", r"\bSao Luis\b", r"\bImperatriz\b", r"\bBraganca,? P",
        r"\bAmazon(as|ia|ica)\b", r"\bAmazonia\b", r"\bAmazon\b", r"\bdo Para\b", r"\bdo Amapa\b", r"\bde Roraima\b",
        r"\bde Rondonia\b", r"\bdo Acre\b", r"\bdo Tocantins\b", r"\bde Mato Grosso\b(?! do Sul)", r"\bdo Maranhao\b",
        r"\bPara State\b", r"\bState of Para\b", r"\bPara, Brazil\b", r"\bINPA\b", r"\bEvandro Chagas\b",
        r"\bHeitor Vieira Dourado\b", r"\bLeonidas e Maria Deane\b", r"\bCEPEM\b",
        r"\b(AM|PA|RO|AC|AP|RR|TO|MT|MA)\s*[,-]?\s*(\d{5}-?\d{3}\s*,?\s*)?Brazil"],
 "PE": [r"\bIquitos\b", r"\bLoreto\b", r"\bPucallpa\b", r"\bUcayali\b", r"\bPuerto Maldonado\b", r"\bMadre de Dios\b",
        r"\bTarapoto\b", r"\bMoyobamba\b", r"\bSan Martin\b", r"\bChachapoyas\b", r"\bYurimaguas\b",
        r"\bAmazonia Peruana\b", r"\bAmazonas, Peru\b", r"\bToribio Rodriguez de Mendoza\b"],
 "CO": [r"\bLeticia\b", r"\bAmazonas, Colombia\b", r"\bCaqueta\b", r"\bFlorencia\b", r"\bPutumayo\b", r"\bMocoa\b",
        r"\bGuaviare\b", r"\bGuainia\b", r"\bInirida\b", r"\bVaupes\b", r"\bMitu\b", r"\bSINCHI\b",
        r"\bUniversidad de la Amazonia\b", r"\bSede Amazonia\b"],
 "EC": [r"\bTena\b", r"\bPuyo\b", r"\bMacas\b", r"\bNueva Loja\b", r"\bLago Agrio\b", r"\bFrancisco de Orellana\b",
        r"\bOrellana\b", r"\bSucumbios\b", r"\bNapo\b", r"\bPastaza\b", r"\bMorona\b", r"\bZamora\b", r"\bIkiam\b",
        r"\bEstatal Amazonica\b", r"\bAmazonia Ecuatoriana\b"],
 "BO": [r"\bPando\b", r"\bCobija\b", r"\bBeni\b", r"\bTrinidad\b", r"\bRiberalta\b", r"\bGuayaramerin\b",
        r"\bRurrenabaque\b", r"\bAmazonica de Pando\b"],
 "VE": [r"\bPuerto Ayacucho\b", r"\bAmazonas, Venezuela\b", r"\bAmazonas State\b", r"\bCiudad Bolivar\b",
        r"\bPuerto Ordaz\b", r"\bCiudad Guayana\b", r"\bSan Felix\b", r"\bBolivar State\b", r"\bEstado Bolivar\b",
        r"\bCAICET\b", r"\bCd\.? Bolivar\b", r"(?i:estado Bolivar)", r"\bUniversidad de Oriente\b.*\bBolivar\b"],
}
PC = {k: re.compile("|".join(v)) for k, v in P.items()}
# CEP ranges for Legal Amazon states
def cep_amz(t):
    for m in re.finditer(r"\b(\d{5})-?\d{3}\b", t):
        c = int(m.group(1))
        if 65000 <= c <= 69999 or 76800 <= c <= 78899: return True
    return False
GF_RX = re.compile(r"French Guiana|Guyane|Cayenne|Kourou|Saint[- ]Laurent[- ]du[- ]Maroni|Matoury|Remire|Maripasoula|\b973\d\d\b|French Guyana", re.I)
SR_RX = re.compile(r"Suriname|Paramaribo", re.I)
GY_RX = re.compile(r"\bGuyana\b|Georgetown, Guyana", re.I)
CTRY_RX = [("BR", r"\bBra[sz]il\b"), ("PE", r"\bPeru\b"), ("CO", r"\bColombia\b"), ("EC", r"\bEcuador\b"),
           ("BO", r"\bBolivia\b"), ("VE", r"\bVenezuela\b"), ("FR", r"\bFrance\b"), ("US", r"\bUSA\b|United States"),
           ("GB", r"\bUK\b|United Kingdom|England|Scotland"), ("NL", r"Netherlands"), ("ES", r"\bSpain\b|Espana"),
           ("PT", r"Portugal"), ("CA", r"\bCanada\b"), ("DE", r"Germany"), ("BE", r"Belgium"), ("CH", r"Switzerland")]

def territory(raw, inst_ccs):
    """raw: affiliation string; inst_ccs: list of country codes from OpenAlex for that affiliation."""
    t = strip(raw)
    if GF_RX.search(t) or "GF" in inst_ccs: return "GF"
    if SR_RX.search(t) or "SR" in inst_ccs: return "SR"
    if GY_RX.search(t) or "GY" in inst_ccs: return "GY"
    cc = inst_ccs[0] if inst_ccs else None
    if cc is None:
        for k, rx in CTRY_RX:
            if re.search(rx, t): cc = k; break
    if cc is None:
        # Amazonian place names alone (no country)
        for k in ["BR","PE","CO","EC","BO","VE"]:
            if k in ("BR",) and (PC[k].search(t) or cep_amz(t)) and not re.search(r"Peru|Colombia|Ecuador|Bolivia|Venezuela", t):
                if re.search(r"Manaus|Belem|Porto Velho|Macapa|Rio Branco|Santarem|INPA|Evandro Chagas", t): return "BR-AMZ"
        return None
    if cc in AMZ_CC:
        amz = bool(PC[cc].search(t)) or (cc == "BR" and cep_amz(t))
        return f"{cc}-AMZ" if amz else f"{cc}-rest"
    return cc
