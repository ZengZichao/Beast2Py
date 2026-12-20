"""Partition management for multi-partition BEAST2 analyses.

Manages multiple sequence alignments with independent or shared models
(site model, clock model, tree) via link/unlink mechanisms.
"""

from __future__ import annotations

from typing import Dict, List, Tuple

from .models import Partition


class PartitionManager:
    """Manage multi-partition model link/unlink relationships.

    In BEAST2, multiple partitions can share models through id/idref references.
    This class tracks which models are shared and provides helpers for
    generating unique model IDs.
    """

    def __init__(self, partitions: List[Partition]):
        """Initialize the partition manager.

        Args:
            partitions: List of Partition objects.
        """
        self.partitions: Dict[str, Partition] = {p.id: p for p in partitions}
        self._validate_links()

    def _validate_links(self) -> None:
        """Validate that all linked_to references are valid.

        Links must target an existing partition, must not be self-referential,
        and the target itself must not link further (chained or cyclic links
        would leave every affected partition referencing a model that is never
        generated).
        """
        for p in self.partitions.values():
            for kind, target, getter in (
                ("clock model", p.clock_model.linked_to, lambda q: q.clock_model.linked_to),
                ("site model", p.site_model.linked_to, lambda q: q.site_model.linked_to),
            ):
                if not target:
                    continue
                if target == p.id:
                    raise ValueError(f"Partition '{p.id}' links its {kind} to itself")
                if target not in self.partitions:
                    raise ValueError(
                        f"Partition '{p.id}' links {kind} to " f"non-existent partition '{target}'"
                    )
                nxt = self.partitions[target]
                if getter(nxt):
                    raise ValueError(
                        f"Partition '{p.id}' links its {kind} to '{target}', "
                        f"which itself links to '{getter(nxt)}'; chained or "
                        f"cyclic links are not supported"
                    )

    @property
    def n_partitions(self) -> int:
        """Return the number of partitions."""
        return len(self.partitions)

    @property
    def partition_ids(self) -> List[str]:
        """Return list of partition IDs."""
        return list(self.partitions.keys())

    def get_partition(self, partition_id: str) -> Partition:
        """Get a partition by ID.

        Args:
            partition_id: Partition identifier.

        Returns:
            The Partition object.

        Raises:
            KeyError: If partition_id is not found.
        """
        return self.partitions[partition_id]

    def get_site_ref(self, partition_id: str) -> str:
        """Get the site model ID/reference for a partition.

        Args:
            partition_id: Partition identifier.

        Returns:
            The site model ID (either own or referenced).
        """
        p = self.partitions[partition_id]
        if p.site_model.linked_to:
            return f"{p.site_model.linked_to}.siteModel"
        return f"{partition_id}.siteModel"

    def get_clock_ref(self, partition_id: str) -> str:
        """Get the clock model ID/reference for a partition.

        Args:
            partition_id: Partition identifier.

        Returns:
            The clock model ID (either own or referenced).
        """
        p = self.partitions[partition_id]
        if p.clock_model.linked_to:
            return f"{p.clock_model.linked_to}.clockModel"
        return f"{partition_id}.clockModel"

    def get_shared_taxon_names(self) -> Tuple[str, ...]:
        """Return the one taxon set every partition shares, in alignment order.

        Beast2Py links every partition to a single tree, so the tree's TaxonSet
        must be the set all alignments agree on -- not the taxa of whichever
        partition happens to be first. The parser enforces the agreement for
        YAML input (``ConfigParser._validate_shared_taxon_space``); a
        ``BEASTConfig`` assembled through the Python API bypasses the parser, so
        this method re-checks and refuses to hand the writer a set that would
        silently omit taxa some partition carries.

        Returns:
            The shared taxon names, in the order the first alignment lists them.

        Raises:
            ValueError: When two partitions disagree on the taxon names.
        """
        partitions = list(self.partitions.values())
        first = partitions[0]
        names = tuple(first.alignment.taxa_names)
        shared = set(names)
        for part in partitions[1:]:
            taxa = set(part.alignment.taxa_names)
            if taxa == shared:
                continue
            missing = sorted(shared - taxa)
            extra = sorted(taxa - shared)
            detail = []
            if missing:
                detail.append(f"missing {', '.join(missing)}")
            if extra:
                detail.append(f"unexpected {', '.join(extra)}")
            raise ValueError(
                f"Partition '{part.id}' (alignment '{part.alignment.id}') and "
                f"partition '{first.id}' (alignment '{first.alignment.id}') do "
                f"not share a taxon set: the second has {'; '.join(detail)}. "
                f"Beast2Py builds one shared tree for every partition, so all "
                f"partitions must name exactly the same taxa."
            )
        return names

    def get_first_alignment_id(self) -> str:
        """Get the alignment id of the first partition.

        Returns:
            The *alignment* id (``partition.alignment.id``) — not the partition
            id. The parser forces the two to be equal, so parsed files agree,
            but partitions built with different ids through the Python API
            would otherwise duplicate the ``<data>`` element and reference an
            alignment that never exists.
        """
        first = next(iter(self.partitions.values()))
        return first.alignment.id

    def alignment_ids(self) -> List[str]:
        """Return the distinct alignment ids in partition order.

        Returns:
            Ordered list of unique alignment ids.
        """
        seen: List[str] = []
        for part in self.partitions.values():
            if part.alignment.id not in seen:
                seen.append(part.alignment.id)
        return seen

    def get_tree_id(self) -> str:
        """Get the tree ID.

        Beast2Py assembles every partition on one shared, linked topology, so
        this is always ``"tree"``. ``Partition.tree`` values other than
        ``"shared"`` are rejected by the parser (see
        ``ConfigParser._validate_tree_ref``) instead of being silently ignored
        as they were before was fixed.

        Returns:
            The tree ID string.
        """
        return "tree"

    def get_n_taxa(self) -> int:
        """Get the number of taxa (from the first partition).

        Returns:
            Number of taxa.
        """
        first = list(self.partitions.values())[0]
        return first.alignment.n_taxa
