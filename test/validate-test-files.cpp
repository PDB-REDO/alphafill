#include <cif++/utilities.hpp>
#include <cif++/validate.hpp>
#include <filesystem>
#include <mcfp/mcfp.hpp>

#include <cif++/cif++.hpp>
#include <zeep/el/object.hpp>
#include <zeep/logger.hpp>

#include <fstream>
#include <sstream>

std::string stream_to_string(const auto &value)
{
	std::ostringstream os;
	os << value;
	return os.str();
}

int main(int argc, char * const argv[])
{
	using namespace cif::literals;

	int result = 0;

	auto &config = mcfp::config::instance();

	config.init("usage: validate <cif-file> <json-file> --pdb-id=<PDBID> --pdb-asym-id=<PDBASYMID>",
		mcfp::make_option<std::string>("pdb-id", "PDB ID"),
		mcfp::make_option<std::string>("pdb-asym-id", "PDB asym ID")
	);

	std::error_code ec;
	config.parse(argc, argv, ec);

	if (ec or config.operands().size() != 2)
	{
		zeep::log_manager::error_log()->warn("{}", stream_to_string(config));
		return 1;
	}

	auto pdb_id = config.get("pdb-id");
	auto pdb_asym_id = config.get("pdb-asym-id");

	// the cif dictionary may be missing...
	if (not cif::load_resource("mmcif_ma.dic"))
		cif::add_file_resource("mmcif_ma.dic", "../rsrc/mmcif_ma.dic");

	// JSON first
	std::ifstream json_in(config.operands().back());
	if (not json_in.is_open())
	{
		zeep::log_manager::error_log()->warn("Could not open json file \"{}\"", config.operands().back());
		return 1;
	}

	auto jdata = zeep::el::object::parse_JSON(json_in);

	auto hits = jdata["hits"];
	if (not hits.is_array() or hits.empty())
	{
		zeep::log_manager::error_log()->warn("Unexpected hits array in json");
		return 1;
	}

	const auto& first_hit = hits[0];
	if (first_hit["pdb_id"] != pdb_id)
	{
		zeep::log_manager::error_log()->warn("First hit pdb_id should be {}", pdb_id);
		result = 1;
	}

	if (first_hit["pdb_asym_id"] != pdb_asym_id)
	{
		zeep::log_manager::error_log()->warn("First hit pdb_asym_id should be {}", pdb_asym_id);
		result = 1;
	}

	auto transplants = first_hit["transplants"];
	if (not transplants.is_array() or transplants.empty())
	{
		zeep::log_manager::error_log()->warn("Unexpected transplants array in json");
		return 1;
	}

	const auto& first_transplant = transplants[0];

	auto compound_id = first_transplant["compound_id"].get<std::string>();
	auto asym_id = first_transplant["asym_id"].get<std::string>();
	
	cif::file f(config.operands()[0]);
	auto &non_polies = f.front()["pdbx_nonpoly_scheme"];
	if (non_polies.empty())
	{
		zeep::log_manager::error_log()->warn("no non-polymers");
		result = 1;
	}

	if (not non_polies.contains("asym_id"_key == asym_id and "mon_id"_key == compound_id))
	{
		zeep::log_manager::error_log()->warn("The nonpoly scheme does not have a corresponding entry with compound_id/asym_id");
		result = 1;
	}

	return result;
}

