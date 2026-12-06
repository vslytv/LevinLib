#pragma once
// =============================================================================
// levins_lib — standalone library for quadric surface intersection
// Module: serialization of inputs and outputs for debugging and logging
// =============================================================================

#include "levin_intersector.h"
#include <string>
#include <iosfwd>

namespace levins_lib {

/// <summary>Version of the serialization format (for future compatibility).</summary>
constexpr int kSerializationVersion = 2;

// =============================================================================
// Serialization (writing)
// =============================================================================

/// <summary>
/// Serializes the input data (IntersectionInput + SolverConfig) to a stream.
/// </summary>
/// <param name="input">Input data.</param>
/// <param name="config">Solver settings.</param>
/// <param name="os">Output stream.</param>
void SerializeInput(
    const IntersectionInput& input,
    const SolverConfig& config,
    std::ostream& os);

/// <summary>
/// Serializes the output data (IntersectionOutput) to a stream.
/// </summary>
/// <param name="output">Intersection result.</param>
/// <param name="os">Output stream.</param>
void SerializeOutput(
    const IntersectionOutput& output,
    std::ostream& os);

/// <summary>
/// Serializes the input data to a file.
/// </summary>
/// <param name="input">Input data.</param>
/// <param name="config">Solver settings.</param>
/// <param name="path">Path to the output file.</param>
/// <returns>true if the file was written successfully.</returns>
bool SerializeInputToFile(
    const IntersectionInput& input,
    const SolverConfig& config,
    const std::string& path);

/// <summary>
/// Serializes the output data to a file.
/// </summary>
/// <param name="output">Intersection result.</param>
/// <param name="path">Path to the output file.</param>
/// <returns>true if the file was written successfully.</returns>
bool SerializeOutputToFile(
    const IntersectionOutput& output,
    const std::string& path);

/// <summary>
/// Serializes the scene, settings, and solution as one document (session).
/// Sections [input], [config], [output] with keys of the legacy format.
/// </summary>
/// <param name="input">Input data.</param>
/// <param name="config">Solver settings.</param>
/// <param name="output">Intersection result.</param>
/// <param name="os">Output stream.</param>
void SerializeSession(
    const IntersectionInput& input,
    const SolverConfig& config,
    const IntersectionOutput& output,
    std::ostream& os);

/// <summary>
/// Serializes a session (scene + settings + solution) to a file.
/// </summary>
/// <param name="input">Input data.</param>
/// <param name="config">Solver settings.</param>
/// <param name="output">Intersection result.</param>
/// <param name="path">Path to the output file.</param>
/// <returns>true if the file was written successfully.</returns>
bool SerializeSessionToFile(
    const IntersectionInput& input,
    const SolverConfig& config,
    const IntersectionOutput& output,
    const std::string& path);

// =============================================================================
// Deserialization (reading) — for bug reproduction
// =============================================================================

/// <summary>
/// Deserializes the input data from a stream.
/// </summary>
/// <param name="is">Input stream.</param>
/// <param name="input">Receives the input data.</param>
/// <param name="config">Receives the solver settings.</param>
/// <returns>true if reading succeeded.</returns>
bool DeserializeInput(
    std::istream& is,
    IntersectionInput& input,
    SolverConfig& config);

/// <summary>
/// Deserializes the input data from a file.
/// </summary>
/// <param name="path">Path to the input file.</param>
/// <param name="input">Receives the input data.</param>
/// <param name="config">Receives the solver settings.</param>
/// <returns>true if the file was read successfully.</returns>
bool DeserializeInputFromFile(
    const std::string& path,
    IntersectionInput& input,
    SolverConfig& config);

/// <summary>
/// Deserializes the output data from a stream (file of SerializeOutput).
/// </summary>
/// <param name="is">Input stream.</param>
/// <param name="output">Receives the intersection result.</param>
/// <returns>true if a solution was found in the stream.</returns>
bool DeserializeOutput(
    std::istream& is,
    IntersectionOutput& output);

/// <summary>
/// Deserializes a session from a stream. Any of the output pointers may
/// be null. A file without a solution (scene only) is read: the solution
/// is left unchanged. The format version is checked leniently.
/// </summary>
/// <param name="is">Input stream.</param>
/// <param name="input">Scene (may be nullptr).</param>
/// <param name="config">Settings (may be nullptr).</param>
/// <param name="output">Solution (may be nullptr).</param>
/// <returns>true if the stream contains at least one section.</returns>
bool DeserializeSession(
    std::istream& is,
    IntersectionInput* input,
    SolverConfig* config,
    IntersectionOutput* output);

/// <summary>
/// Deserializes a session from a file.
/// </summary>
/// <param name="path">Path to the session file.</param>
/// <param name="input">Scene (may be nullptr).</param>
/// <param name="config">Settings (may be nullptr).</param>
/// <param name="output">Solution (may be nullptr).</param>
/// <returns>true if the file was read successfully.</returns>
bool DeserializeSessionFromFile(
    const std::string& path,
    IntersectionInput* input,
    SolverConfig* config,
    IntersectionOutput* output);

} // namespace levins_lib
