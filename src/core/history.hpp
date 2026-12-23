// history.hpp: undo / redo of scene edits (Edit → Undo, Redo).
//
// The history holds snapshots of what the user builds: the element list and the dye rakes. The
// view and the plot settings are not part of it, so undo never pans the plot or flips a View
// option. commit() records the scene as it is now; the caller commits once an edit is finished
// (a drag released, a slider let go, a sweep stopped), so a whole gesture is one undo step. A
// commit that changes nothing adds no step, and a new step clears the redo list.
#pragma once

#include "core/dye.hpp"
#include "core/scene.hpp"

#include <cstddef>
#include <optional>
#include <utility>
#include <vector>

namespace pfl {

struct SceneSnapshot {
    std::vector<SceneElement> elements;
    std::vector<DyeRake> rakes;

    friend bool operator==(const SceneSnapshot&, const SceneSnapshot&) = default;
};

SceneSnapshot snapshotOf(const Scene& scene);
// `scene` with the elements and rakes of `snapshot`; its view and plot settings are kept.
void restore(Scene& scene, SceneSnapshot snapshot);

// The undo and redo lists of a mode's snapshots (the 3D mode has its own, see app/app3d.cpp). `Snapshot`
// is any copyable type with operator==.
template <typename Snapshot>
class SnapshotHistory {
public:
    explicit SnapshotHistory(std::size_t limit = 200) : m_limit(limit) {}

    // Forgets every step: `current` is the scene as loaded.
    void reset(Snapshot current) {
        m_committed = std::move(current);
        m_undo.clear();
        m_redo.clear();
    }

    // Records `current` as a new step if it differs from the last commit. Returns whether it did.
    bool commit(Snapshot current) {
        if (current == m_committed) return false;
        m_undo.push_back(std::exchange(m_committed, std::move(current)));
        if (m_undo.size() > m_limit) m_undo.erase(m_undo.begin());
        m_redo.clear();
        return true;
    }

    bool canUndo() const { return !m_undo.empty(); }
    bool canRedo() const { return !m_redo.empty(); }

    // `current` is committed first (an edit not yet committed is the step undone). Returns the
    // snapshot to show, or nullopt if there is nothing to undo.
    std::optional<Snapshot> undo(Snapshot current) {
        commit(std::move(current));
        if (m_undo.empty()) return std::nullopt;
        m_redo.push_back(std::exchange(m_committed, std::move(m_undo.back())));
        m_undo.pop_back();
        return m_committed;
    }

    // Returns the snapshot to show, or nullopt if there is nothing to redo (or `current` holds an
    // edit made after the last undo, which ends the redo list).
    std::optional<Snapshot> redo(Snapshot current) {
        commit(std::move(current));
        if (m_redo.empty()) return std::nullopt;
        m_undo.push_back(std::exchange(m_committed, std::move(m_redo.back())));
        m_redo.pop_back();
        return m_committed;
    }

private:
    std::size_t m_limit;
    Snapshot m_committed;
    std::vector<Snapshot> m_undo; // oldest first
    std::vector<Snapshot> m_redo; // the next redo last
};

using EditHistory = SnapshotHistory<SceneSnapshot>;

} // namespace pfl
